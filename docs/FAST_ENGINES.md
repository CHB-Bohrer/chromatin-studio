# Fast engines and exact restart

Three additions for long runs of the complete model (chromatin, proteins, marks, nucleosome sites, cohesin, tethers, genes):

| Piece | Module | What it is |
| --- | --- | --- |
| Compiled engine | `chromatin_studio/compiled.py` | All forces and the integrator in one compiled CPU loop (numba, one thread). Needs `pip install -r requirements-fast.txt`. |
| OpenMM coupled engine | `chromatin_studio/openmm_coupled.py` | All forces and the integrator on the OpenMM device (GPU or CPU). Needs `requirements-polychrom.txt`. |
| Exact checkpoints | `chromatin_studio/checkpoint.py` | The complete state in one file; a continued run is the run that would have happened anyway. |
| Long-run driver | `python -m chromatin_studio.longrun` | Runs a model for a requested length with periodic checkpoints, a bounded summary file and automatic resume. |

Both engines keep the reaction rules of the reference engine: the same `advance_reactions` code runs, unchanged, on the same state object. Only the motion is computed elsewhere. Nothing here changes the NumPy engine's results or its seed replay.

## What changes, and what does not

**Block stepping.** The reference engine moves every particle one step and then runs all reactions for one step. The fast engines move the particles `reaction_interval` steps (K) without returning to Python, then run all reactions once for the interval K·dt with the hazards frozen over that interval. The move-then-react order is the reference engine's.

- **K = 1** is the reference scheme with the motion computed by a different kernel. In normal use the fast engines draw their Gaussian noise from their own stream, so a run is statistically equivalent to the NumPy engine and not the same trajectory. For verification the compiled engine can use the model's generator instead (`reference_stream=True`); it then reproduces the NumPy engine step for step (see Evidence).
- **K > 1** is a longer operator-splitting interval for the reactions only. It is a numerical parameter like dt, with the same caveat as dt in the reference engine: the result must be checked against a smaller value. A reaction can then fire at most once per site per K·dt in the families that draw one event per interval, and a free protein moves K steps between binding attempts.
- `coupled.suggest_reaction_interval(config)` returns the largest K for which the fastest configured rate fires with probability at most 0.02 per interval (4 for the `coarse_1kb` placeholder rates). It reads the configured constants only; it is a starting point, not a guarantee.
- The mechanics step dt, the substep rule and every force law are unchanged. The compiled engine works in double precision. The OpenMM engine uses the precision of its platform (mixed precision on CUDA: single-precision forces, double-precision positions).
- Reversible links (protein to chromatin, protein to protein, cohesin) keep their harmonic law. In the OpenMM engine they are a pair force with a cutoff that starts where the spring energy is 30 kT (`link_energy`). The host measures the longest link at each reaction step: beyond 80% of the cutoff the cutoff grows by half (opposing springs, such as lamina tethers pulling on a cohesin loop, can stretch a link far beyond thermal lengths), and a link found at or beyond the cutoff stops the run, so a spring is never silently lost. The compiled engine has no cutoff.
- Both engines are still **operator split** and are **not an exact global Gillespie process**. Neither adds a physical clock: all times are reduced units.

Nothing in the model is refused by the fast engines. Individual RNA records and promoter paths run in the reaction step as before. Rate tables (`bead_rate_table`), affinities and every other reaction parameter are read from the configuration by the unchanged reference code, so a refitted table is used by all engines without touching them.

## Running

```sh
# compiled engine, 100,000 steps of the default 1 kb model, resumable
python -m chromatin_studio.longrun --preset coarse_1kb --steps 100000 --reaction-interval 4 --out <run folder>

# the same on a GPU
python -m chromatin_studio.longrun --preset coarse_1kb --engine openmm-coupled --platform CUDA --steps 100000 --out <run folder>

# stop it (Ctrl-C writes a checkpoint) and run the same command again: it continues
```

`<run folder>` is run data and belongs outside the repository (under the `runs_dir` or `local_scratch` key of `local_paths.yaml`). It receives `checkpoint.cschk` (and the one before it), `samples.jsonl` (one summary line per `--sample-every` steps) and `run.json` (configuration, engine, hashes, where it was resumed). `--hours` converts with the provisional polymer clock of the model's resolution and says so; that clock is not an accepted calibration and converts polymer time only.

In Python:

```python
from chromatin_studio.compiled import CompiledSimulation
from chromatin_studio import checkpoint

run = CompiledSimulation(config, reaction_interval=4)   # or openmm_coupled.CoupledSimulation(config, platform="CUDA")
run.step(10_000)
run.snapshot()            # the reference engine's snapshot; all its attributes are available on the object
checkpoint.save(run, path)
run = checkpoint.load(path)
```

### Before a production run: check the engine for your model

A fast engine's result is only as good as the check behind it for that model and that process. Two commands, both writing their reports outside the repository:

```sh
# 1. Compiled engine at a reaction interval of 1: the same simulation as the NumPy engine?
#    Step for step on the same random numbers. Minutes; does not depend on how rare an event is.
python tools/fast_engine/shadow.py --config <model.json> --steps 4000 --out <report.json>

# 2. The reaction interval you intend to use, and the OpenMM engine: replica statistics.
#    List the reference first. Name the slowest relaxation time of the processes you compare (--tau,
#    reduced time) and the observables the comparison is about (--headline); burn in for 5 and
#    sample for 10 of those times. The report grades itself and says what it could not resolve.
python tools/fast_engine/equivalence.py --config <model.json> --engines compiled:1 compiled:4 compiled:16 \
    --steps 40000 --burn 13500 --sample-every 80 --replicas 8 \
    --grade --tau 5 --headline chromatin_bonds.tf largest_cluster --out <report.json>

# 3. Loop size and chain conformation need many extruder lifetimes: slow_observables.py (Evidence, below).
```

Read the second report in this order: the grade line (research grade, or preliminary and why), the verdict, the largest \|z\| and its observable, then the "not resolved" list. An observable in that list was not tested to 10%, whatever the verdict says: more replicas or more steps are needed before relying on it. Repeat the second check whenever the kinetic rates change, because the admissible reaction interval depends on the fastest rate.

## Exact restart

A checkpoint stores positions, every reaction state, event buffers, counters, both random generators and, for the compiled engine, the positions its pair lists were built at. `checkpoint.load` verifies the file's hash and refuses a checkpoint written by different simulation source code or library versions; `allow_changed=True` (`--allow-changed`) continues anyway, records that in `run.json`, and is then a valid run but not the identical one.

| Engine | Continuation | Checked |
| --- | --- | --- |
| NumPy | bit-identical | tests, six presets and a model with probabilistic cohesin barriers |
| compiled | bit-identical on the same machine and libraries, also when stopped inside a reaction interval | tests, four models; driver test compares a stopped-and-continued run with an uninterrupted one |
| OpenMM coupled, Reference platform | bit-identical | test |
| OpenMM coupled, CPU platform | not identical: differs by about 1e-9 after 38 steps (single-precision pair forces and a neighbour list the checkpoint does not hold) | measured, cloud CPU |
| OpenMM coupled, CUDA | identical in one test: `coarse_1kb`, K = 4, 202 steps, checkpoint, 198 more; position difference 0 and the same bonds. One device and one model, not a guarantee | `tools/fast_engine/gpu_check.py`, RTX 2060, mixed precision, 2026-12-25 |

Save-run exports and cluster bundles remain what they were: fresh starts with recorded seeds, not checkpoints. Load only checkpoint files you wrote yourself; the loader builds only this package's simulation classes, NumPy arrays and plain containers, but a checkpoint is still a program state.

## Evidence (numerical checks of one implementation against another)

All of this was run on 2026-12-25 on a 4-core cloud CPU (one core per run) unless a row names the GPU; none of it is a comparison with experiments.

**How much simulated time these checks cover.** They are short. One step of `coarse_1kb` is 0.004 time units, about 14 µs on the provisional clock, so a 4,000-step check covers about 50 ms and a 40,000-step check about half a second of a 2 Mb region. That is why they finish in minutes while a production run of one simulated hour needs days. A short statistical check cannot say anything about a process that rarely happens within it. The checks below are therefore of two kinds: a step-for-step comparison, whose strength does not depend on how often something happens, and statistical comparisons that state which processes they exercised and how small a difference they could have seen.

**Where each engine stands** (2026-12-25). "Identical" is the step-for-step test; "consistent" is a statistical comparison that found no difference at the stated resolution; "preliminary" follows the project standard in [RESEARCH_GRADE.md](RESEARCH_GRADE.md) and means the comparison is not yet long or complete enough to count as a test.

| Process | Compiled, K = 1 | Compiled, larger K | OpenMM coupled (CPU platforms, RTX 2060) |
| --- | --- | --- | --- |
| Forces and motion | identical to the NumPy engine, all 15 presets | same kernel; K does not enter | forces within 8×10⁻⁶ on the GPU, 10⁻¹² on CPU platforms |
| Protein binding, pairwise links, pool exchange | identical | K = 4: consistent with the NumPy engine in a run that meets the standard (**research grade**, numerical check). K = 16: about 2% off in pool size and in HP1 residence time, so too coarse where 2% matters | consistent on the RTX 2060 at K = 1 and 4 in the pool model (32 × 40,000 steps, 22 of 23 observables to 10%), and at K = 4 on `coarse_1kb` (8 replicas, 27 of 39 observables to 10%); neither graded, **preliminary** |
| Clusters of many molecules forming and dissolving | identical for 20,000 steps on `cluster_turnover` (10,817 on `sticker_cluster`, then rounding grows) | On `cluster_turnover`, in a run that meets the standard (**research grade**, numerical check): K = 1 and K = 4 consistent with the NumPy engine (cluster size to 2%, formation and dissolution rates to 5–6%, bonds to 0.5%). **K = 16 is different**: 2% more bonds (z 9.8), clusters 4% larger and formed 9% more of the time, 8% fewer formations and dissolutions | consistent at K = 1 and 4 on the home RTX 3090 against the NumPy engine, in a run with the design of the CPU comparison that graded itself **research grade** (numerical check): largest \|z\| 0.8 and 1.8, a 10% difference detectable in 17 of 17 observables |
| Transcription switching, RNA, nucleosome turnover | identical | consistent at K = 2 and 8 in two runs; in the longer one (12 × 250,000 steps) transcript rates and genes on differ by 5–8% with 16–17% detectable. **Preliminary**: gene activity varies between replicas for longer than the run | consistent on the RTX 2060 at K = 1 and 2 (32 × 30,000 steps; transcripts, genes on and RNA to 10%, binding per species only to 19–34%). **Preliminary**: a 54-unit run |
| Loop size, chain conformation | identical | extruder rule alone: no K dependence larger than 2%; full comparison **not yet run** | **not validated** |
| Exact restart | bit-identical | bit-identical | identical in one GPU test |

Every `coarse_1kb` number in this guide (speeds, the CPU and GPU rare-binding comparisons) was obtained before 2026-12-26, when the preset carried the published 4.8 kT enhancer–promoter well on 11 of its 2,000 beads; it now carries 0.3 kT (`coarse_1kb_config("published")` gives the earlier model). None of them has been repeated on the capped preset.

Use the compiled engine at K = 1 where a result must not depend on any of this; use a larger K or the GPU engine for a result only after the comparison for that model and process, at the rates in use.

### Step for step on the same random numbers (compiled engine, K = 1)

`tools/fast_engine/shadow.py` runs the NumPy engine and the compiled engine side by side. The compiled engine is given the model's own random generator (`reference_stream=True`), so both consume the same random numbers in the same order. After every step the complete state is compared: every bond, mark, nucleosome, cohesin, tether, gene state, polymerase, RNA count, pool, event record, counter and the generator itself must be equal, and every real number must agree within 10⁻⁹. Any difference in the forces, the pair lists, the substep rule, the order of operations or the number of random draws would show as a difference here within a few steps.

| Models | Steps | Result | What happened in the runs |
| --- | --- | --- | --- |
| 14 of the 15 presets | 4,000 each | identical; positions within 9×10⁻¹⁴ to 5×10⁻¹¹ | up to 2,666 recorded binding, nucleosome and tether events per run; gene switches in 10 presets (up to 21) and transcripts started in 9 (up to 67) |
| `nucleosome_transcription`, `nucleosome_locus`, `nucleosome_access` | 20,000 each | identical; positions within 2×10⁻¹⁰ | 29, 22 and 8 gene switches; 82, 45 and 43 transcripts started; 1,060 to 2,010 recorded events |
| `manuscript_locus` | 16,039 of 20,000 | identical while compared; then rounding passed 10⁻⁹ | 30 gene switches, 68 transcripts started, 877 recorded events |
| `condensate_pool` (hybrid protein pool: molecules bind chromatin, pair up and exchange with the pool; one bond per molecule, so nothing larger than a pair forms) | 20,000 | identical; positions within 6×10⁻¹³ | 513 recorded events, molecules entering and leaving the pool throughout |
| `sticker_cluster` (60 molecules with three bonds each; the largest cluster grows to most of them and dissolves) | 10,817 of 20,000 | identical while compared; then rounding passed 10⁻⁹ | 61 protein links at the end; bonds forming and breaking throughout |
| `cluster_turnover` (the same molecules on an 8-bead chain with a shorter bond lifetime; a cluster of half of them forms and dissolves about once per 8 time units) | 20,000 | identical; positions within 6×10⁻¹¹ | bonds forming and breaking throughout (46 formations per time unit in the statistical run) |
| `tethered_envelope` (`nuclear` with an ellipsoidal envelope and lamina tethers) | 20,000 | identical; positions within 4×10⁻¹¹ | 2,405 recorded events, 13 gene switches, 30 transcripts started |
| `phase_separation` (dense droplet of IDR chains, 50 substeps per step) | 662 of 1,200 | identical while compared; then rounding passed 10⁻⁹ | no reactions in this model |

Two runs of a chaotic system that differ in the last digit drift apart exponentially, and the two engines differ in the last digit of every force. The comparison therefore ends when a position differs by more than the tolerance. The control (`--control`) shows that this is the model and not the engine: the NumPy engine compared with itself, started with every coordinate moved by one unit in the last place, stays within 10⁻⁹ for 988 steps of `phase_separation`, and the difference grows at the same rate in both cases (tenfold in 100 to 130 steps; the compiled engine's difference is 6 to 8 times the control's from step 10 on).

This is the strongest statement available for the compiled engine at a reaction interval of 1: on these runs it is the same simulation as the NumPy engine, including transcription switching, pool exchange and every binding event that occurred. It is in the test suite on six models (12 to 60 steps). It does not cover a reaction interval above 1, which has no reference to follow, and it does not cover the OpenMM engine, which has its own integrator and noise. Those two rest on the statistical comparisons below.

### Replica statistics (reaction intervals above 1, and the OpenMM engine)

- **Forces.** Compiled kernel against the reference engine's own force routine at the same state: largest relative difference 2e-15 over all 15 presets, and with reservoir pools, hybrid pools and lamina tethers. OpenMM coupled engine on the Reference platform: at most 3e-15 over all 15 presets. Both are in the test suite.
- **Pair lists never miss a pair.** The same noise with list margins and with a rebuild at every substep gives the same trajectory to 2e-15 after 60 steps (three presets in the tests, six measured).
- **Substep rule.** `fast_substeps` equals `Simulation.integration_substeps` on every preset.
- **Same statistics.** `tools/fast_engine/equivalence.py`, replica means of time-averaged observables after burn-in against the NumPy engine; every engine starts replica r from the same initial state. Results are in the table below.

Against the NumPy engine. "Observables" counts those that vary; "largest \|z\|" is the largest difference of replica means in units of its standard error, over all observables. With 8 to 19 observables per row, values up to about 2.5 are expected by chance; the tool flags 3.5.

| Model | Engine | Replicas × steps | Observables | Largest \|z\| |
| --- | --- | --- | --- | --- |
| `coarse_1kb` (default 1 kb model) | compiled K = 1 / 4 / 16 | 8 × 4,000 | 14 | 2.1 / 2.5 / 3.0 |
| `nuclear` (bodies, cohesin, a gene) | compiled K = 1 / 4 / 16 | 32 × 5,000 | 16 | 1.0 / 0.7 / 1.4 |
| `epigenetic` (reader-writer marks) | compiled K = 1 / 4 / 16 | 32 × 5,000 | 10 | 0.8 / 1.2 / 1.6 |
| hybrid pool (molecules bind, pair and exchange with a well-mixed pool) | compiled K = 1 / 4 / 16 | 32 × 6,000 | 8 | 1.3 / 2.4 / 1.5 |
| `nucleosome_transcription` (remodeler, polymerases, RNA) | compiled K = 1 / 4 | 24 × 4,000 | 19 | 2.2 / 1.7 |
| `phase_separation` (IDR chains, attraction wells; includes the number of protein contacts) | compiled K = 1 / 4 | 16 × 2,000 | 5 | 1.3 / 1.2 |
| `nuclear` with an ellipsoidal envelope and lamina tethers | compiled K = 1 | 16 × 3,000 | 19 | 1.4 |
| `nuclear` | OpenMM coupled, CPU platform, K = 1 / 4 | 16 × 3,000 | 19 | 2.1 / 1.8 |
| Sox2 locus (`sox2_locus` study: 2,000 beads, cohesin with CTCF barriers from ChIP-seq, extrusion 16× compressed, dt 0.01) | compiled K = 1 / 16 / 64 | 16 × 20,480 | 4 | 0.7 / 1.2 / 0.9 |
| `nuclear` with envelope and tethers | OpenMM coupled, CPU platform, K = 1 | 16 × 3,000 | 19 | 1.9 |
| `coarse_1kb` | OpenMM coupled, CUDA (RTX 2060, mixed precision), K = 1 / 4 / 16 | 8 × 4,000 | 15 | 2.5 / 2.1 / 1.9 |
| `phase_separation` | OpenMM coupled, CUDA (RTX 2060, mixed precision), K = 1 / 4 | 8 × 2,000 | 5 | 1.6 / 1.2 |

No observable is beyond the threshold in any row. The `coarse_1kb` comparison has the fewest replicas because the NumPy engine needs 34 ms per step there; its largest values are loop size (K = 16, z = +3.0) and protein mobility (z = −2.0 to −2.5 at all three K, with 6% more bound HP1 in the same runs).

Reaction interval against K = 1 on the compiled engine, which is cheap enough for more replicas:

| Model | Replicas × steps | K = 4 | K = 16 | K = 64 |
| --- | --- | --- | --- | --- |
| `coarse_1kb` | 24 × 6,000 | largest \|z\| 1.8 | 1.9 | 2.8: bound HP1 +4%, bound p300 +8%, protein mobility −3% |
| `epigenetic` | 48 × 8,000 | 2.1 | 2.2 | 1.1 |
| hybrid pool | 48 × 8,000 | 1.4 | 1.0 | 2.8: protein mobility +9%, pooled molecules −4% |

With the placeholder rates of these models, these short runs cannot tell K = 4 or K = 16 apart from K = 1 at a precision of a few percent. The longer runs below can: K = 16 is off by about 2% in fast binding. At K = 64 the shifts in protein binding and mobility point the same way in two models; use at most 16 until this is repeated with calibrated rates. `suggest_reaction_interval` gives 4 for `coarse_1kb`, which is the conservative choice.

### Long comparisons aimed at slow and rare processes

The tables above compare time averages over a few thousand steps. They could not have seen a difference in how often a condensate forms, a gene switches or a rare bond appears. These runs are longer, use more replicas, and also compare event rates, residence times and the size and persistence of fluctuations (`rate.*`, `residence.*`, `*.sd`, `*.lag1`). "Resolved" is the number of observables in which a difference of 10% of the reference mean would have been detected (95% interval); the range in brackets is the smallest detectable difference of the named observables.

**Binding, pairwise links and pool exchange** (`--model condensate_pool`: 40 molecules bind chromatin, pair up and exchange with a well-mixed pool). **This is not a condensate test, although an earlier version of this guide called it one:** the model allows one bond per molecule, so its largest cluster is a pair (1.8 molecules on average). The cluster test is further down. 64 replicas × 40,000 steps (first 4,000 discarded), against the NumPy engine. About 30,000 chromatin binding events and 3,100 protein-link formations per engine.

| Engine | Largest \|z\| | Resolved to 10% | Binding and unbinding rates | Residence time | Link formation rate | Largest cluster (pairs): fluctuation, persistence | Pool size: mean, fluctuation |
| --- | --- | --- | --- | --- | --- | --- | --- |
| compiled K = 1 | 2.0 | 23 of 23 | −1.2% (z −2.0), −1.1% (±1%) | +0.9% (±2%) | +1.5% (±5%) | +1.8% (±5%), +0.9% (±2%) | +0.1% (±1%), −1.3% (±3%) |
| compiled K = 4 | 1.6 | 23 of 23 | 0.0%, −0.3% (±1%) | +0.2% (±2%) | +0.1% (±5%) | +1.8% (±5%), +1.5% (±2%) | −0.1% (±1%), +0.5% (±3%) |
| compiled K = 16 | 2.4 | 23 of 23 | +0.3%, +0.2% (±1%) | +0.9% (±2%) | +1.0% (±5%) | +0.8% (±5%), +0.1% (±2%) | −1.5% (z −2.4, ±1%), +1.8% (±3%) |

No observable is flagged. The one value worth watching is the pool size at K = 16 (1.5% fewer pooled molecules, z = −2.4): the earlier run at K = 64 showed the same sign at −4%. `suggest_reaction_interval` gives 5 for this model; 16 is beyond it.

**The same comparison run to the standard** (`--grade`: 32 replicas alternating two kinds of starting conformation, 52,000 steps of which 12,000 are discarded, that is 7 and 24 chromatin residence times of 3.3 time units; headline observables named before the run: bound molecules, largest cluster, pool size, protein links, binding and unbinding rates, residence time, link formation rate). All criteria are met for K = 1, 4 and 16 (stationarity |z| at most 2.1, the two kinds of start 1.7, standard error at most 0.48 of half the 10% allowance), so this comparison is **research grade** as a numerical check. Result: K = 1 and K = 4 agree with the NumPy engine in all eight (largest |z| 1.6 and 1.8; differences within ±2% except protein links −4 ± 4.5% at K = 4). At K = 16 the pool again holds fewer molecules, −2.0% (z −2.7), for the third time with that sign, and bound molecules are up 1.5% (z +1.7). The report was written with a relaxation time of 2 units (the pair lifetime); the lengths in residence times above use the longer chromatin residence time.

The approach from the initial state (all molecules start explicit; `--burn 0 --windows 4`, 64 × 4,000 steps) is consistent in every quarter of the run for K = 1, 4 and 16 (largest \|z\| 1.8, 1.8, 1.7 over 51 observables each; 37 resolved to 10%, the rest to 11–23%).

**Transcription switching on and off** (`--preset nucleosome_transcription`: two genes, seven protein species, nucleosome turnover). 32 replicas × 30,000 steps (first 3,000 discarded), against the NumPy engine. Per engine about 1,000 gene switches, 4,500 transcripts started and 13,000 chromatin binding events.

| Engine | Largest \|z\| | Resolved to 10% | Gene switching rate | Transcripts started, completed | Genes on: mean, persistence | Nucleosome eviction rate | Mature RNA |
| --- | --- | --- | --- | --- | --- | --- | --- |
| compiled K = 1 | 2.5 | 30 of 63 | +14.9% (z +2.5, ±11%) | +0.3%, −0.9% (±6%) | +2.1% (±4%), −1.8% (±2%) | +2.2% (z +1.5, ±3%) | −5.0% (z −1.6, ±6%) |
| compiled K = 2 | 1.6 | 29 of 63 | +8.1% (z +1.4, ±12%) | +3.9%, +2.2% (±6%) | +3.6% (±4%), −1.7% (±2%) | +2.6% (z +1.6, ±3%) | −0.8% (±7%) |
| compiled K = 8 | 2.6 | 30 of 63 | +0.9% (±13%) | −1.7%, −0.8% (±7%) | +0.3% (±5%), −0.3% (±2%) | +0.6% (±3%) | −2.5% (±7%) |

Nothing is flagged (limit 3.5; among 195 comparisons two or three values beyond 2.5 are expected by chance, and two occurred). The largest value sits in the K = 1 row, the one engine that is known to be the same simulation as the reference (step for step, above), which shows how large chance is in a table like this. What this run does not resolve: the binding rate of each single protein species (±19–31%) and the residence time of the rarest species (±26–47%). `suggest_reaction_interval` gives 2 for this model; 8 is beyond it.

**The transcription comparison at ten RNA lifetimes** (compiled K = 2 and 8 against K = 1; 12 replicas × 250,000 steps from two kinds of start, first 84,000 discarded, 332 time units measured per replica; `--grade --tau 33.4`, the RNA lifetime; headline observables named before the run: genes on, switching rate, transcripts started and completed, mature RNA, nucleosome occupancy, eviction rate). **Verdict: consistent**, 131 comparisons, largest \|z\| 2.3 and 2.2 (NPM1 residence time, not a headline observable).

| Headline observable | K = 2 | K = 8 | Smallest detectable difference |
|---|---:|---:|---:|
| Genes on (1.12 in the reference) | +7.8% | −5.0% | 16–17% |
| Gene switching rate | +6.4% | −5.4% | 16–18% |
| Transcripts started / completed | +6.4% / +6.6% | −5.9% / −5.1% | 16–17% |
| Mature RNA | +5.8% | −2.7% | 14–16% |
| Nucleosome occupancy | −0.5% | +0.5% | 1% |
| Nucleosome eviction rate | +0.8% | −3.1% (z −1.4) | 4% |

**Label: still preliminary**, for the three reasons its report gives. Production was 9.94 RNA lifetimes where 10 are required (the run was sized two time units short). The replicas do not agree with each other on the RNA level (R-hat 1.40–1.55; 1.08–1.28 for genes on and nucleosome occupancy; the K = 8 RNA level drifts, z 3.2): gene activity has a slow component, longer than the RNA lifetime, that these runs do not average over. It has not been identified. Because of it the transcript rates are known only to 16–17%, where the standard asks for 10%. The time-averaged number of active genes is 1.12 here and was 1.7 in the 54-unit runs above, so those short runs compared a transient. No difference between reaction intervals was found in either; a difference of up to about 16% in transcript rates could still hide. Time per step while sharing the cores with another run: 4.9, 3.3, 0.94 ms.

**A cluster of many molecules forming and dissolving** (`--model sticker_cluster`: 60 molecules with three bonds each in a small sphere; in a pilot the largest bond-connected cluster moved between about 10 and 57 molecules, with a correlation time of roughly 10 time units). `--cluster-thresholds 12 30` counts a formation when the largest cluster reaches 30 molecules and a dissolution when it falls back to 12. The comparison: NumPy and compiled K = 1, 2, 4, 16; 16 replicas × 180,000 steps (first 30,000 discarded, 300 time units measured per replica), half of the replicas from a compact chain start. In the NumPy engine the largest cluster holds 32.5 ± 0.8 of the 60 molecules on average, varies by 10 molecules over time and counts as formed 93% of the time; each engine saw 73–93 formations, as many dissolutions and about 130,000 bond formations. **Verdict: consistent** (84 comparisons; largest \|z\| 1.5, 1.0, 1.5, 2.1).

| Observable | K = 1 | K = 2 | K = 4 | K = 16 | Smallest detectable difference |
|---|---:|---:|---:|---:|---:|
| Largest cluster, mean | +1.4% | +1.3% | −0.3% | +1.4% | 6–9% |
| Largest cluster, fluctuation over time | −2.1% | +1.7% | −1.1% | +2.1% | 6–8% |
| Fraction of time the cluster is formed | −0.4% | −1.7% | +0.3% | +1.8% | 4–5% |
| Bonds between molecules | +0.3% | +0.3% | 0.0% | +0.9% (z +2.1) | 1% |
| Bond formation rate | +0.9% | +0.4% | −0.1% | 0.0% | 1% |
| Cluster formations per time unit (0.016) | +5% | +21% | +8% | −5% | 43–47% |

**Label: preliminary** for all four, by the report's own grade, and for reasons that matter. The formation and dissolution rates are known only to about 45%, so a difference of that size would not have been seen. The cluster's correlation time (7–8 time units) is not resolved by 300 time units per replica; the standard asks for 50 correlation times, about 420. Replicas started from a compact chain have smaller clusters than those started from a random walk in all five engines (z between −1.0 and −3.1): the 120-bead chain does not relax within the run and the cluster feels it. R-hat is 1.14–1.15 at K = 1 and 2, and the K = 16 cluster size drifts (z 2.8). Every engine has the same mix of starts, so the engines are compared fairly, but these are not equilibrium values of the model. Time per step: NumPy 0.91 ms, compiled 0.73, 0.39, 0.20, 0.07 ms. These are clusters held by reversible bonds between stickers; the engine makes no claim of liquid–liquid phase separation.

**The cluster comparison sized to the standard** (`--model cluster_turnover`). The model was changed so that a run can meet the standard, not the standard: the chain is 8 beads, whose end-to-end vector relaxes in 72 time units (measured in a pilot of 4 × 2,400 units), and bonds break at 1.1 per time unit instead of 0.5, so that the largest cluster (24 of 60 molecules on average, 12 to 42 for 90% of the time) crosses from at most 12 to at least 30 molecules and back about once per 8 time units. NumPy and compiled K = 1, 4, 16; 16 replicas × 600,000 steps from two kinds of chain start; the first 200,000 steps discarded (400 time units, 5.5 chain relaxation times) and 800 time units measured per replica (11 chain relaxation times, about 330 cluster correlation times). Headline observables named before the run: largest cluster, fraction of time formed, bonds, bond formation rate, cluster formation rate, cluster dissolution rate. Each engine saw about 1,600 formations, as many dissolutions and 600,000 bond formations. Source 3e36c3b, clean tree.

| Headline observable (NumPy value) | K = 1 | K = 4 | K = 16 | Smallest detectable difference |
|---|---:|---:|---:|---:|
| Largest cluster, mean (24.2 molecules) | −1.5% (z −1.4) | −0.1% | **+4.1% (z +4.1)** | 2% |
| Fraction of time formed (0.68) | −1.7% | +1.5% | **+8.7% (z +4.4)** | 4–5% |
| Cluster formations per time unit (0.128) | −0.9% | +1.0% | −7.9% (z −2.6) | 5–6% |
| Cluster dissolutions per time unit (0.128) | −1.0% | +1.2% | −7.6% (z −2.5) | 5–6% |
| Bonds between molecules (50.5) | −0.4% (z −1.7) | +0.2% | **+2.0% (z +9.8)** | 0.5% |
| Bond formations per time unit (46.5) | −0.2% | +0.1% | +0.1% | 0.5% |

**K = 1 and K = 4: research grade and consistent with the NumPy engine.** Every criterion of the standard is met (correlation times measured and resolved, 1.2–2.5 time units; stationarity \|z\| at most 1.4; the two kinds of start agree, \|z\| at most 2.3 against a limit of 2.67; R-hat at most 1.01; standard error at most 0.29 of half the 10% allowance; for K = 4 the reaction-interval criterion, \|z\| 1.0). A 10% difference would have been detected in all 17 observables; the largest \|z\| outside the headline set is 2.6. This is a numerical check that the engines run the same model; it says nothing about whether the model describes a real condensate.

**K = 16 is not equivalent for clusters.** Holding the bond-breaking rate fixed over 16 steps lengthens each bond's life by about k·K·dt/2 = 1.8%, and 2.0% more bonds are found. The cluster amplifies this: it is 4% larger, counts as formed 9% more of the time, and forms and dissolves 8% less often; the molecules also move less (z −6.4). `suggest_reaction_interval` gives 2 for this model. Time per step: NumPy 0.68 ms, compiled 0.55, 0.14, 0.045 ms.

The first attempt at this run (800,000 steps per replica) was stopped by the cloud session's two-hour limit on background commands before it wrote its report, so the run was repeated at 600,000 steps; nothing of the first attempt is used.

**A droplet forming from the mixed start** (`--preset phase_separation`, no burn-in, four time windows, 16 replicas × 2,000 steps, K = 4 against K = 1 of the compiled engine): consistent in every window (largest \|z\| 1.1 over 49 comparisons, 22 of 24 resolved to 10%). This model has attraction wells and no bonds.

**Rare binding on the 1 kb default** (`coarse_1kb`, K = 4 and 16 against K = 1 of the compiled engine, 16 replicas × 40,000 steps): about 12,000 binding events of HP1, 1,500 of p300 and 170 of the activator per replica. K = 4: nothing flagged (largest \|z\| 2.8, bound p300 +3.1%; HP1 residence time +0.1 ± 0.2%). **K = 16 is flagged:** HP1 stays bound 1.8% longer (1.518 to 1.546 time units, z = +7.2) and 1.4% more HP1 is bound (z = +4.1). That is the size expected from holding an unbinding rate k fixed over an interval K·dt, which lengthens the mean bound time by about k·K·dt/2 (2.1% here). 31 of 40 observables were resolved to 10%; protein links (±35%), their formation rate (±27%) and the activator's binding rate (±12%) were not. The gene of this model did not switch on in any replica, so this run says nothing about transcription. Not graded against the standard (one kind of start).

**What follows for choosing K.** A larger K shifts every fast first-order process by about k·K·dt/2. `suggest_reaction_interval` keeps k·K·dt at or below 0.02, a shift of at most 1%, and K = 4 for `coarse_1kb` showed none within 0.2–3%. K = 16 buys a factor 2.5 in speed for a 2% shift in the fastest binding; use it only where that is acceptable, and say so with the result. **Collective quantities amplify the shift:** in the cluster model a 2% longer bond life became a 4% larger cluster and 9% more time spent formed, so for anything that assembles, stay at or near the suggested value (K = 4 showed no difference there, with 2% detectable in cluster size and 5–6% in the formation rate).

**What these runs are and are not.** They are much longer than the first tables and they exercise the processes named, but by the project's research-grade standard ([RESEARCH_GRADE.md](RESEARCH_GRADE.md)) they remain **preliminary**: one kind of starting state, a burn-in of about four residence times instead of five, and no stationarity or between-replica check in the report. `equivalence.py --grade` now writes that grade into its report (replicas alternate two kinds of starting conformation; `--tau` is the slowest relaxation time of the processes compared and `--headline` the observables the comparison is about, both named before the run); the graded reruns of these two comparisons are listed under Limits and open items.

### Slow observables: loop size and chain conformation

**Status: preliminary; the run that would settle it is written and tested but has not been run to the end.** None of the comparisons above can test loop size or chain conformation. An extruder of the 1 kb model stays on the chain for 7,500 time units and a 125 kb separation needs about 33,000 to relax ([RESEARCH_GRADE.md](RESEARCH_GRADE.md)); the runs above last 50 to 160. Two engines started from the same state therefore agree on these whatever they do.

What exists:

- **Compiled engine, K = 1.** Covered by the step-for-step test, which does not depend on run length: every extruder position and every coordinate is the reference engine's own at every step.
- **The extruder rule alone, K = 1, 4, 16.** Extruders move by a rule that does not read the three-dimensional state (Poisson steps and an exponential lifetime, both exact for any interval), so the rule can be run by itself for a thousand lifetimes. On `loop_turnover_fast` (extruders 100 times faster and unloading 375 times faster than the 1 kb model, so each reaction step carries a 100 to 375 times larger probability than in production), 6 runs of 1,000 lifetimes per interval (`slow_observables.py --model loop_turnover_fast --extruder-alone 1000`): unloading rate 0.0979 ± 0.0008, 0.1000 ± 0.0006, 0.1000 ± 0.0004 per time unit (configured 0.1000) and mean loop 56.7 ± 0.5, 56.8 ± 0.4, 55.6 ± 0.5 beads. A second set of 6 runs at K = 1 with other seeds gave 0.1018 ± 0.0009 and 55.2 ± 0.5. The two K = 1 sets differ from each other by more than K = 4 or 16 differ from their mean (in unloading rate by 3 standard errors, which happens by chance about once in 300 pairs), so the honest reading is: no dependence on K larger than 2%, with run-to-run scatter somewhat larger than six runs suggest.
- **A tool for the full question** (`tools/fast_engine/slow_observables.py`): every engine for 5 + 10 extruder lifetimes per replica, 8 replicas with two kinds of starting conformation, loop size, largest loop, legs at CTCF sites, unloading rate, and mean squared separation and contact frequency at 8 to 256 kb. It measures the relaxation time of the separation vectors and tests chain observables only up to the separation the run has equilibrated; it prints the rest as not tested. Each comparison carries the grade of `chromatin_studio.sampling`. Since 2027-01-01 every limit in it is the standard's own (`sampling.z_limit`, standard version 1.2, the owner's choice): the 4.55% level shared among the tested observables and, because the errors come from 8 replicas, Student's t for the degrees of freedom of each comparison (7 for a drift over 8 replicas, about 3 to 6 for two families of 4 starts, about 7 to 14 for two engines of 8 replicas). With 4 tested observables that is a limit of about 2.9 to 3.4 for an engine difference, against 2.53 from the normal distribution; the tool has no limit of its own, and the report gives each observable's degrees of freedom and limit. A difference between two reaction intervals that is clear but bounded below 1% is accepted by the standard (version 1.1) and printed with the comparison. Replicas write exact checkpoints and continue after an interruption (tested: the interrupted run is the uninterrupted one).

**The model follows the presets' enhancer–promoter well (changed 2026-12-26).** `loop_turnover` and `loop_turnover_fast` carried the published 4.8 kT well on their 4 sticky beads. The presets `coarse_1kb` and `jusuf2026_1kb` now cap that well at 0.3 kT, because at 4.8 kT sticky beads that come together stay together on this engine's soft core (PROJECT_STATUS, 2026-12-26; preliminary). Both models now carry 0.3 kT, so that the comparison vouches for the model that runs will use and is not held up by a stuck state that has nothing to do with the engines. The earlier model is kept as `loop_turnover_published`. The well is not the owner's final choice; if the published well comes back, the comparison has to be run on that model. Seed replays of the two models change with this. The extruder-alone numbers above do not (the rule does not read positions; checked: identical output with either well); the 4-replica trial and its follow-up seeds were run with the 4.8 kT well. Step for step against the NumPy engine with the capped well: both models identical for 4,000 steps.

What is missing: the run itself, on `loop_turnover` (360 kb of the 1 kb model with its CTCF sites, sticky elements at the capped strength and two extruders at the 1 kb rates): 28 million steps per replica, about 27 core-hours for K = 1 and K = 4 on the compiled engine. It was started in the cloud on 2026-12-25 and lost when the session was interrupted before its first checkpoint; a cloud session does not hold a run of this length, so it belongs on the PC:

```sh
python tools/fast_engine/slow_observables.py --model loop_turnover --engines compiled:1 compiled:4 compiled:16 \
    --out <run folder> --workers 4          # give the same command again to continue; --analyse-only for the report so far
```

The NumPy engine is not in that list because it would need about 20 hours per replica on this model; the compiled engine at K = 1 stands in for it on the strength of the step-for-step test. The OpenMM engine can be added (`openmm-coupled:4:CUDA --device-index N`), about 4 GPU-hours per replica.

**A lesson from the trial run.** A first trial with 4 replicas per engine on the fast model reported a 39% larger mean loop at K = 4 than at K = 1 (z = 3.9). It was chance: the four K = 1 replicas happened to lie close together (37 to 40 beads) and so produced a small standard error. Twenty-two seeds at K = 1 give 56.0 beads, fourteen at K = 4 give 56.5, and the rule alone gives 56.3. The report had labelled itself preliminary for having fewer than 8 replicas. With 4 replicas a standard error is itself uncertain by 40%; do not read a z value from so few. (Under the Student's t limit of standard version 1.2 that comparison, with 4 replicas each, would have been allowed a larger z than under the normal limit the trial used; the trial is not regraded here.)

## Speed

`coarse_1kb` (2,000 beads with 10,000 nucleosome sites, 72 proteins, cohesin, one gene), one cloud CPU core per run (Xeon 2.3 GHz) with four runs side by side, averaged over the equivalence runs above:

| Engine | ms per step | One hour of polymer time (2.6×10⁸ steps at the provisional 3.40 ms per unit, which is preliminary) |
| --- | --- | --- |
| NumPy | 26–34 | 80–100 days |
| compiled, K = 1 | 10–11 | about 32 days |
| compiled, K = 4 | 2.9–3.1 | about 9 days |
| compiled, K = 16 (shifts the fastest binding by about 2% and cluster properties by 4–9%, see Evidence) | 1.2 | about 4 days |
| compiled, K = 64 (not recommended, see above) | 0.8 | about 2.5 days |
| OpenMM coupled, CPU platform, K = 25 | 6–10 | slower than the compiled engine on a CPU |
| OpenMM coupled, CUDA (RTX 2060), K = 1 / 4 / 16 / 64 | 11.7 / 3.7 / 1.2 / 0.57 (one run of 3,200 steps each) | about 36 / 11 / 3.7 / 1.8 days; K = 64 not recommended |

Where the time goes in the compiled engine: the motion costs 0.3–0.7 ms per step (more as H3K9me3 spreads and more beads attract each other); one reaction step costs 6–8 ms in Python (marks 3.4, binding 2.1, the substep rule 1.3, the rest under 1) and is paid once per K steps. The NumPy engine spends about 21 ms per step on the motion and 6 ms on reactions.

The hour estimates use a clock that is not an accepted calibration (range 1.9–4.7 ms per unit, preliminary) and convert polymer time only; protein and transcription rates are not in seconds. For ~2,000 particles a compiled CPU loop is as fast as the GPU: the device needs 0.33–0.77 ms per step on the RTX 2060 against 0.3–0.7 ms for the compiled loop on a cloud core, and in both the Python reaction step (8–11 ms per call on that PC, 6–8 ms in the cloud) takes most of the time up to K = 16. A GPU is expected to matter for much larger systems, which is untested.

### A larger time step does not help

`coarse_1kb` at dt 0.004 uses 47% of the step the stability rule allows (the limit is set almost equally by the chromatin bonds and by the excluded volume of the fastest protein). Doubling dt to 0.008 with the reaction interval halved gives the same statistics: 24 replicas × 7,680 reference steps, compiled engine, largest |z| 1.8 (dt 0.008, K = 2, against dt 0.004, K = 4) and 1.7 (dt 0.008, K = 8). It gives no speed, because once H3K9me3 has spread the rule exceeds its threshold at dt 0.008 and splits every step in two. The usable headroom is a factor of about 1.6, worth at most 1.3 in wall time at a reaction interval of 0.064 time units, and it would change a preset and its seed replay. Not changed.

## Limits and open items

- The compiled engine uses one CPU thread. Run independent replicas on the other cores.
- The reaction step is still Python and now takes most of the time at small K. A second pass (2026-12-25) removed a sort the mark step did not need and compiled the mark-well term of the substep rule: 0.9 ms less per reaction step (5.7 to 4.8 ms, best of 60 on one state), with every NumPy replay and every compiled trajectory checked unchanged. What is left is spread over many small Python loops (binding 2.0, marks 1.9, pair search 1.1), so a further large gain needs the binding and mark steps in compiled code. Before that pass, `coarse_1kb`: about 6 ms per reaction step (marks 3.4, binding 2.1, the rest under 1).
- Exactness of a compiled-engine checkpoint across different machines is not claimed (compiled code and math libraries can differ in the last digit).
- **GPU:** One check has run on a GPU (2026-12-25, RTX 2060, CUDA, mixed precision, OpenMM 8.6.1 development build, source commit f83d763; one run of `tools/fast_engine/gpu_check.py` while another job used the second GPU of the same PC). Forces: largest relative difference from the reference forces 7.9×10⁻⁶ over all 15 presets (`phase_separation`; `coarse_1kb` 2.6×10⁻⁶), as expected in mixed precision. Restart: identical in the one test. Speed: the table above; the link interaction group made every interval slower (by 5–27%), so it stays off on CUDA. The report is in the run folders (`local_scratch`, `fast-engine/gpu_check_2060.json`), not in the repository. Statistics: the two CUDA rows of the table above (source commit f19fad5, 8 replicas; reports `equivalence_cuda_*.json` in the same folder). What those two comparisons do not cover: no gene switched on in the 1 kb runs, the condensate model formed no protein bonds (attraction wells and motion only), and with 8 replicas a twofold difference in a rare count such as protein links would not be flagged. A longer comparison on the pool model followed (RTX 2060, mixed precision, 32 replicas × 40,000 steps, source c4e4105, against the NumPy engine): K = 1 largest \|z\| 1.5, K = 4 2.2, a 10% difference detectable in 22 of 23 observables (protein links 10–11%); it tests binding, pairs and pool exchange, not clusters, and its timings are unusable because the card paused for heat 652 times. Transcription on the GPU followed (relayed 22:23 UTC; `nucleosome_transcription`, 32 replicas × 30,000 steps, source c4e4105, same card, against the NumPy engine): consistent, K = 1 largest \|z\| 1.9, K = 2 2.0; about 1.7 genes on in all three; transcripts started and completed, genes on and both RNA rows resolved to 10%, the switching rate to 11–13%, binding per species only to 19–34%; nucleosome sliding and pools did not occur. At 54 time units it is **preliminary** and compares the same transient as the CPU run of that length. Rare binding on `coarse_1kb` on the GPU followed (relayed 2026-12-26 13:28 UTC; 8 replicas, K = 4): consistent, largest \|z\| 2.1 (protein links), none above 3; a 10% difference would have been detected in 27 of 39 observables. Not resolved: protein-link formation rate 69%, protein links 60% and their fluctuation 40%, the activator's bound number, rates and residence time 13–21%, largest-cluster fluctuation 20%, loop size 19%, protein contacts 12–17%. With 8 replicas and no grade it is **preliminary**, and it says nothing about loops or links. It used `coarse_1kb` as it was before 2026-12-26, with the published 4.8 kT enhancer–promoter well; its agreement applies to that version of the preset, not to the capped one. Clusters forming and dissolving on the GPU followed (`rg_cuda_cluster`, finished 2026-12-27 on the home RTX 3090 after a first run on the RTX 2060 was lost to a PC crash; `cluster_turnover`; the command requested was that of the CPU comparison, 16 replicas × 600,000 steps, with `openmm-coupled:1:CUDA` and `openmm-coupled:4:CUDA` against the NumPy engine; what follows is the relayed summary, the report itself is on the PC and was not read here): consistent, and the report grades both comparisons **research grade** on the six headline observables (largest cluster, time formed, bonds, bond formation rate, cluster formation and dissolution rates). Largest \|z\| 0.8 (formation rate) at K = 1 and 1.8 (largest cluster) at K = 4; a 10% difference would have been detected in all 17 observables. Like the CPU result it is a numerical check on one model. Its times per step (1.3 ms NumPy, 2.0 and 1.0 ms on the card) are not speeds: three workers shared the card, it paused for heat 209 times and the CPU was busy. K = 16 was not run on the GPU; the CPU comparison found it different. **Not done on a GPU:** loops, a transcription or rare-binding comparison that meets the standard, a model with tethers. Always pass `--device-index` on a machine with more than one card.
- The interactive app still runs the NumPy engine. The fast engines are reached through Python and the long-run driver.
- On small models with few reactions, handing the state back to the compiled loop after every reaction step costs about 45% of a K = 1 step (measured on `loop_turnover`: 310 µs per step, of which the motion itself is 80). Skipping it when a reaction step changed nothing is an open optimisation.
- The transcription comparison does not meet the standard yet, also after the rerun at ten RNA lifetimes (Evidence above): gene activity in `nucleosome_transcription` has a slow component that 332 time units per replica do not average over. A run that could meet it needs replicas several times longer and about four times the data, at least 16 core-hours; it is listed for the PC.
- Convergence in K has been checked on the models listed above with placeholder rates. Repeat `equivalence.py` (list `compiled:1` first) after the kinetic rates are calibrated, because the admissible K depends on the fastest rate.
