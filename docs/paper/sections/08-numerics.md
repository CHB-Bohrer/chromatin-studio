<!--
Section: How time is advanced (numerics)
Update when: step ordering, operator splitting, sub-stepping, RNG/seed-replay rules, or backends change.
Code: chromatin_studio/engine.py (step, advance_reactions, integration_substeps, _probability),
      openmm_backend.py, openmm_native.py, batch.py, cluster.py,
      coupled.py, compiled.py, openmm_coupled.py, checkpoint.py, longrun.py (fast engines, exact restart).
Sources: AGENTS.md "Scientific distinctions", README.md "Two available integration backends", docs/PROJECT_STATUS.md "GPU and scale status", docs/FAST_ENGINES.md.
-->

# How time is advanced

::: {.box}
**Short version.** Each step first moves all particles, then updates all the reactions using the new positions, in a fixed order. Inside each reaction family the random events are drawn exactly for rates held fixed over the step. Coupling between families is approximate (operator splitting), so results should be checked at a smaller time step.
:::

## One step

![**One simulation step.** Mechanics (possibly in several sub-steps) moves every particle. Then the reaction families run in this order, each seeing the state left by the previous one. The rates of each family are frozen for the step.](figures/fig-step.svg){#fig:step width=100%}

The order inside `advance_reactions` is: protein binding and release, nucleosome turnover, nucleosome sliding, marks, cohesin, tethers, and finally genes and RNA. A spatial search tree of the chromatin positions is built once per step and shared by binding and mark spreading.

## What is exact and what is not

- **Exact, given frozen rates.** Two-state flips (marks, nucleosomes) use the exact two-state probability. Promoter paths and initiations are drawn as exact event sequences inside the step. Sliding events and competing binding encounters are ordered by exponential clocks.
- **Approximate.** Rates depend on positions and on other states, but they are held fixed over a step, and the families run one after another. This is called **operator splitting**. It is accurate when $\Delta t$ is small compared with the fastest reaction and the fastest motion that matters. The whole simulation is therefore **not** an exact global Gillespie simulation. The safe practice is to repeat key results at a smaller $\Delta t$.
- **Mechanical sub-steps** protect stability only. They do not refine the reaction updates.

## Randomness and replay

One random number generator, seeded from the model's `seed`, drives the whole run. Two promises follow from it:

1. **Observers do not disturb.** Snapshots, rate tables, event logs and charts never draw a random number.
2. **New features are invisible when off.** An optional mechanism that is disabled draws no extra numbers, so an old model with the same seed gives the identical trajectory. For example, a `binding_capacity` that is never reached, or a model without a nucleus, replays exactly.

Changes to the core rules (such as the move to exact within-step promoter paths in v0.9) do change replay, and are recorded as such. Saved runs and cluster bundles are fresh starts with recorded seeds, not exact restart checkpoints. Exact restart is a separate file (see "Long runs" below).

## Backends and speed

| Backend | What runs where | Status |
|---|---|---|
| NumPy (reference) | Everything on the CPU. | Default; all features. About 2.1 ms per step for the 2,000-bead baseline. |
| OpenMM adapter | OpenMM integrates motion; the CPU still computes forces and reactions. | Works, but is *slower* on a GPU (2.8–3.6 ms per step) because data crosses to the device every sub-step. |
| OpenMM native | All forces and integration on the GPU. | Bare polymers, plus one-bead proteins whose only activity is attraction-mode wells (Section 3); refuses any other chemistry. About 60 µs per step for the bare baseline, about 35 times faster, and statistically equivalent to NumPy within 0.3%. Forces match the CPU engine to 10⁻¹² (Reference platform) and 10⁻⁴ (CUDA mixed precision). |

With attraction wells, the GPU uses a fixed sub-step count that allows for up to 12 close contacts per bead, and finer sub-steps for the first 500 steps, because the initial placement allows overlaps down to 0.65 of contact. The steep core is capped at half the contact distance (about 4,000 $k_BT$) so that it cannot overflow in single precision. Measured on an RTX 3090 that was shared with other runs, so the numbers are pessimistic: 0.4–0.7 ms per step for bare chains of 5,000–50,000 beads, and 9–16 ms per step for 10,000–50,000 beads plus 5,000–20,000 droplet proteins.

## Long runs: fast engines and exact restart

The three backends above either evaluate the forces in Python or refuse models with chemistry. Two further engines run the **complete** model for long simulations. They are used from Python and from a command-line driver, not from the app.

| Engine | What runs where | Status |
|---|---|---|
| Compiled | All forces and the integrator in one compiled CPU loop (one thread). Reactions in Python. | Forces equal the reference forces to 2×10⁻¹⁵ on all 15 presets. Statistically consistent with NumPy on seven models. |
| OpenMM coupled | All forces and the integrator on the OpenMM device. Reactions on the host. | Forces equal the reference forces to 3×10⁻¹⁵ on OpenMM's Reference platform, and two models are statistically consistent with NumPy on its CPU platform. On one GPU (RTX 2060, mixed precision) the forces agree to 8×10⁻⁶ on all presets and two models are statistically consistent with NumPy (8 replicas each). On a second GPU (RTX 3090) the cluster model of this section agrees with NumPy at $K$ = 1 and 4 in a comparison that meets the standard of Section 10. Loops are untested on a GPU. |

Both keep the reaction code of the reference engine unchanged. What changes is the rhythm (the step diagram above still applies, with its first box repeated): the particles move $K$ steps without returning to Python, then all reaction families run once for the interval $K\,\Delta t$, with their rates frozen over it. $K$ is called the **reaction interval**.

- With $K = 1$ this is the reference scheme. In normal use the random kicks come from a separate generator, so a run is statistically equivalent to the NumPy engine and not the same trajectory. For verification the compiled engine can be given the model's own generator, and it then follows the NumPy engine step for step (below).
- With $K > 1$ the reactions see a longer frozen interval. This is a numerical setting like $\Delta t$ and must be checked the same way, against a smaller value. The code suggests a starting value from the fastest configured rate (at most a 2% chance per interval; $K = 4$ for the default model's placeholder rates).
- The step $\Delta t$ of the motion, the sub-step rule and every force law are unchanged. The coupled scheme is still operator split and still not an exact global Gillespie simulation.

**Is it the same simulation?** The strongest test does not rely on statistics. The compiled engine at $K = 1$ and the NumPy engine were run side by side on the same random numbers, and the complete state was compared after every step: every bond, mark, nucleosome, cohesin, tether, gene state, polymerase, RNA count and pool had to be equal, and every coordinate equal to 10⁻⁹. Fourteen of the fifteen presets were identical over 4,000 steps (coordinates within 5×10⁻¹¹), four transcription models over 16,000 to 20,000 steps (8 to 30 gene switches and 43 to 82 transcripts each), a model in which a condensate forms from and dissolves into a protein pool over 20,000 steps, and a model with lamina tethers over 20,000 steps. In the dense droplet preset the two engines were identical for 662 steps, after which rounding differences had grown past 10⁻⁹; the NumPy engine compared with itself after a change in the last digit of every coordinate lasted 988 steps, with the same growth rate, so this is the sensitivity of the model and not a difference between the engines. This test covers the compiled engine at $K = 1$ only.

**Is the physics the same at larger $K$, and on the OpenMM engine?** These can only be compared statistically, and a comparison tests only what changes during its runs. **[Preliminary for slow observables]** The first comparisons ran 2,000 to 8,000 steps (8 to 32 replicas, seven models, $K$ = 1, 4 and 16, against the NumPy engine): they test fast observables such as bound proteins and mobility, and no observable differed by more than 3.0 standard errors, where up to about 2.5 is expected by chance among this many comparisons. Chain size and loop size cannot change in that time, so their agreement there is not a test. $K = 64$ shifted protein binding and mobility by 3–9% in two models. Longer comparisons were then aimed at the processes the short ones could not see, each stating the smallest difference it could have detected: in a model where molecules bind chromatin, pair up and exchange with a protein pool (32 replicas of 52,000 steps from two kinds of start, a run that meets the standard of Section 10), $K$ = 1 and 4 agreed with the NumPy engine in bound molecules, pool size, binding rates and residence time to 2%, while $K = 16$ held 2% fewer molecules in the pool; on the 1 kb default (16 replicas of 40,000 steps) $K = 4$ showed no difference and $K = 16$ lengthened the residence time of the fastest binder by 1.8% (7 standard errors), the size expected from holding a rate fixed over the longer interval; in a transcription model (32 replicas of 30,000 steps, about 1,000 gene switches and 4,500 transcripts per engine), $K$ = 1, 2 and 8 agreed in transcript rates to 6–7%, gene switching to 11–13% and nucleosome turnover to 3%, while the binding rate of each single protein species was resolved only to 19–31%. A transcription rerun over ten RNA lifetimes (12 replicas of 250,000 steps from two kinds of start, $K$ = 2 and 8 against 1) again found no difference, with gene activity and transcript rates within 8% and 16–17% detectable; it is still preliminary by the standard of Section 10, because replicas disagree on the RNA level (R-hat 1.4–1.6): gene activity in that model has a slow component longer than the RNA lifetime, which the runs do not average over. The 1 kb comparison is also preliminary (one kind of starting state). In a model in which clusters of up to 57 of 60 molecules form and dissolve (16 replicas of 180,000 steps), $K$ = 1, 2, 4 and 16 agreed with the NumPy engine in cluster size, time spent formed and bond number to 2%; that comparison is also preliminary (the cluster's correlation time was not resolved, the result depended on the chain's starting conformation, and the formation rate itself was known only to 45%). A second cluster model was then built so that a run could meet the standard (an 8-bead chain that relaxes in 72 time units, a cluster of half of the 60 molecules forming and dissolving about once per 8 time units; 16 replicas of 600,000 steps from two kinds of start, about 1,600 formations per engine). There $K$ = 1 and $K = 4$ agree with the NumPy engine in cluster size to 2%, in the formation and dissolution rates to 5–6% and in bond number to 0.5%, in a comparison that meets every criterion of Section 10 as a numerical check. $K = 16$ does not: bonds live 2% longer, and the cluster amplifies that to a 4% larger cluster that is formed 9% more of the time. A separate comparison for loop size and chain conformation runs every engine for 15 extruder lifetimes per replica and grades itself against the research-grade standard (Section 10); the extruder rule by itself gives the same unloading rate and loop size at $K$ = 1, 4 and 16 to within 2%, and the full run is pending. All of these used the placeholder rates; the admissible $K$ must be rechecked once rates are calibrated. This is a numerical check of one implementation against another, not a comparison with experiments.

**Speed of the default 1 kb model** (2,000 beads, 10,000 nucleosome sites, 72 proteins, cohesin, one gene; one cloud CPU core per run, four runs side by side):

| Engine | ms per step |
|---|---|
| NumPy | 26–34 |
| Compiled, $K = 1$ | 10–11 |
| Compiled, $K = 4$ | 2.9–3.1 |
| Compiled, $K = 16$ (shifts the fastest binding by about 2%) | 1.2 |
| Compiled, $K = 64$ | 0.8 |

In the NumPy engine about 21 ms of each step moves the particles and 6 ms runs the reactions. The compiled loop moves them in 0.3–0.7 ms, so at small $K$ the Python reaction step (6–8 ms each time it runs) is what remains. With the provisional 1 kb clock of Section 11 (3.4 ms per time unit, known to a factor of two), one hour of polymer time is about 2.6×10⁸ steps: roughly 80–100 days on the NumPy engine, 9 days at $K = 4$ and 4 days at $K = 16$ on one such core. Protein and transcription rates are not yet in seconds, so this converts polymer time only.

**Exact restart.** A run of days must survive interruptions. A checkpoint file stores the complete state: positions, every reaction state, counters and the random generators. A run continued from it is the same run, number for number, as one that was never stopped. This holds for the NumPy engine and for the compiled engine on the same machine with the same software, and it is tested by comparing a stopped-and-continued run with an uninterrupted one. For the OpenMM coupled engine it holds on the Reference platform, and on a GPU it held in the one test made (RTX 2060, 400 steps), which is not a guarantee for other devices. A checkpoint written by different source code is refused unless the user asks for it, and the run is then marked as not being the identical continuation. The driver `python -m chromatin_studio.longrun` writes a checkpoint every few minutes and resumes from the last one when started again.

## Running at scale

From the interface you can export any draft model as a cluster bundle: the validated model, job settings, Slurm scripts and hashes. On the cluster, `python -m chromatin_studio.batch` checks the hashes and runs one replica per job, streaming results to disk with the actual backend recorded. The app prepares jobs but does not submit them.
