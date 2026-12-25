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
#    List the reference first. Run long enough that the processes you care about happen many times;
#    the report says which observables it resolved to 10% and which it could not.
python tools/fast_engine/equivalence.py --config <model.json> --engines compiled:1 compiled:4 compiled:16 \
    --steps 40000 --burn 4000 --sample-every 80 --replicas 32 --out <report.json>
```

Read the second report in this order: the verdict, the largest \|z\| and its observable, then the "not resolved" list. An observable in that list was not tested to 10%, whatever the verdict says: more replicas or more steps are needed before relying on it. Repeat the second check whenever the kinetic rates change, because the admissible reaction interval depends on the fastest rate.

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

### Step for step on the same random numbers (compiled engine, K = 1)

`tools/fast_engine/shadow.py` runs the NumPy engine and the compiled engine side by side. The compiled engine is given the model's own random generator (`reference_stream=True`), so both consume the same random numbers in the same order. After every step the complete state is compared: every bond, mark, nucleosome, cohesin, tether, gene state, polymerase, RNA count, pool, event record, counter and the generator itself must be equal, and every real number must agree within 10⁻⁹. Any difference in the forces, the pair lists, the substep rule, the order of operations or the number of random draws would show as a difference here within a few steps.

| Models | Steps | Result | What happened in the runs |
| --- | --- | --- | --- |
| 14 of the 15 presets | 4,000 each | identical; positions within 9×10⁻¹⁴ to 5×10⁻¹¹ | up to 2,666 recorded binding, nucleosome and tether events per run; gene switches in 10 presets (up to 21) and transcripts started in 9 (up to 67) |
| `nucleosome_transcription`, `nucleosome_locus`, `nucleosome_access` | 20,000 each | identical; positions within 2×10⁻¹⁰ | 29, 22 and 8 gene switches; 82, 45 and 43 transcripts started; 1,060 to 2,010 recorded events |
| `manuscript_locus` | 16,039 of 20,000 | identical while compared; then rounding passed 10⁻⁹ | 30 gene switches, 68 transcripts started, 877 recorded events |
| `condensate_pool` (hybrid protein pool: clusters nucleate from the pool and dissolve into it) | 20,000 | identical; positions within 6×10⁻¹³ | 513 recorded events, molecules entering and leaving the pool throughout |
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
| hybrid pool (condensate forms and dissolves through a well-mixed pool) | compiled K = 1 / 4 / 16 | 32 × 6,000 | 8 | 1.3 / 2.4 / 1.5 |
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

With the placeholder rates of these models, K = 4 and K = 16 cannot be told apart from K = 1 at a precision of a few percent. At K = 64 the shifts in protein binding and mobility point the same way in two models; use at most 16 until this is repeated with calibrated rates. `suggest_reaction_interval` gives 4 for `coarse_1kb`, which is the conservative choice.

### Long comparisons aimed at slow and rare processes

The tables above compare time averages over a few thousand steps. They could not have seen a difference in how often a condensate forms, a gene switches or a rare bond appears. These runs are longer, use more replicas, and also compare event rates, residence times and the size and persistence of fluctuations (`rate.*`, `residence.*`, `*.sd`, `*.lag1`). "Resolved" is the number of observables in which a difference of 10% of the reference mean would have been detected (95% interval); the range in brackets is the smallest detectable difference of the named observables.

**Condensate through a protein pool** (`--model condensate_pool`: 40 molecules, clusters nucleate from a well-mixed pool, bind chromatin, and dissolve back into the pool). 64 replicas × 40,000 steps (first 4,000 discarded), against the NumPy engine. About 30,000 chromatin binding events and 3,100 protein-link formations per engine.

| Engine | Largest \|z\| | Resolved to 10% | Binding and unbinding rates | Residence time | Link formation rate | Cluster size: fluctuation, persistence | Pool size: mean, fluctuation |
| --- | --- | --- | --- | --- | --- | --- | --- |
| compiled K = 1 | 2.0 | 23 of 23 | −1.2% (z −2.0), −1.1% (±1%) | +0.9% (±2%) | +1.5% (±5%) | +1.8% (±5%), +0.9% (±2%) | +0.1% (±1%), −1.3% (±3%) |
| compiled K = 4 | 1.6 | 23 of 23 | 0.0%, −0.3% (±1%) | +0.2% (±2%) | +0.1% (±5%) | +1.8% (±5%), +1.5% (±2%) | −0.1% (±1%), +0.5% (±3%) |
| compiled K = 16 | 2.4 | 23 of 23 | +0.3%, +0.2% (±1%) | +0.9% (±2%) | +1.0% (±5%) | +0.8% (±5%), +0.1% (±2%) | −1.5% (z −2.4, ±1%), +1.8% (±3%) |

No observable is flagged. The one value worth watching is the pool size at K = 16 (1.5% fewer pooled molecules, z = −2.4): the earlier run at K = 64 showed the same sign at −4%. `suggest_reaction_interval` gives 5 for this model; 16 is beyond it.

The approach from the initial state (all molecules start explicit; `--burn 0 --windows 4`, 64 × 4,000 steps) is consistent in every quarter of the run for K = 1, 4 and 16 (largest \|z\| 1.8, 1.8, 1.7 over 51 observables each; 37 resolved to 10%, the rest to 11–23%).

## Speed

`coarse_1kb` (2,000 beads with 10,000 nucleosome sites, 72 proteins, cohesin, one gene), one cloud CPU core per run (Xeon 2.3 GHz) with four runs side by side, averaged over the equivalence runs above:

| Engine | ms per step | One hour of polymer time (2.6×10⁸ steps at the provisional 3.40 ms per unit) |
| --- | --- | --- |
| NumPy | 26–34 | 80–100 days |
| compiled, K = 1 | 10–11 | about 32 days |
| compiled, K = 4 | 2.9–3.1 | about 9 days |
| compiled, K = 16 | 1.2 | about 4 days |
| compiled, K = 64 (not recommended, see above) | 0.8 | about 2.5 days |
| OpenMM coupled, CPU platform, K = 25 | 6–10 | slower than the compiled engine on a CPU |
| OpenMM coupled, CUDA (RTX 2060), K = 1 / 4 / 16 / 64 | 11.7 / 3.7 / 1.2 / 0.57 (one run of 3,200 steps each) | about 36 / 11 / 3.7 / 1.8 days; K = 64 not recommended |

Where the time goes in the compiled engine: the motion costs 0.3–0.7 ms per step (more as H3K9me3 spreads and more beads attract each other); one reaction step costs 6–8 ms in Python (marks 3.4, binding 2.1, the substep rule 1.3, the rest under 1) and is paid once per K steps. The NumPy engine spends about 21 ms per step on the motion and 6 ms on reactions.

The hour estimates use a clock that is not an accepted calibration (range 1.9–4.0 ms per unit) and convert polymer time only; protein and transcription rates are not in seconds. For ~2,000 particles a compiled CPU loop is as fast as the GPU: the device needs 0.33–0.77 ms per step on the RTX 2060 against 0.3–0.7 ms for the compiled loop on a cloud core, and in both the Python reaction step (8–11 ms per call on that PC, 6–8 ms in the cloud) takes most of the time up to K = 16. A GPU is expected to matter for much larger systems, which is untested.

### A larger time step does not help

`coarse_1kb` at dt 0.004 uses 47% of the step the stability rule allows (the limit is set almost equally by the chromatin bonds and by the excluded volume of the fastest protein). Doubling dt to 0.008 with the reaction interval halved gives the same statistics: 24 replicas × 7,680 reference steps, compiled engine, largest |z| 1.8 (dt 0.008, K = 2, against dt 0.004, K = 4) and 1.7 (dt 0.008, K = 8). It gives no speed, because once H3K9me3 has spread the rule exceeds its threshold at dt 0.008 and splits every step in two. The usable headroom is a factor of about 1.6, worth at most 1.3 in wall time at a reaction interval of 0.064 time units, and it would change a preset and its seed replay. Not changed.

## Limits and open items

- The compiled engine uses one CPU thread. Run independent replicas on the other cores.
- The reaction step is still Python and now takes most of the time at small K. A second pass (2026-12-25) removed a sort the mark step did not need and compiled the mark-well term of the substep rule: 0.9 ms less per reaction step (5.7 to 4.8 ms, best of 60 on one state), with every NumPy replay and every compiled trajectory checked unchanged. What is left is spread over many small Python loops (binding 2.0, marks 1.9, pair search 1.1), so a further large gain needs the binding and mark steps in compiled code. Before that pass, `coarse_1kb`: about 6 ms per reaction step (marks 3.4, binding 2.1, the rest under 1).
- Exactness of a compiled-engine checkpoint across different machines is not claimed (compiled code and math libraries can differ in the last digit).
- **GPU:** One check has run on a GPU (2026-12-25, RTX 2060, CUDA, mixed precision, OpenMM 8.6.1 development build, source commit f83d763; one run of `tools/fast_engine/gpu_check.py` while another job used the second GPU of the same PC). Forces: largest relative difference from the reference forces 7.9×10⁻⁶ over all 15 presets (`phase_separation`; `coarse_1kb` 2.6×10⁻⁶), as expected in mixed precision. Restart: identical in the one test. Speed: the table above; the link interaction group made every interval slower (by 5–27%), so it stays off on CUDA. The report is in the run folders (`local_scratch`, `fast-engine/gpu_check_2060.json`), not in the repository. Statistics: the two CUDA rows of the table above (source commit f19fad5, 8 replicas; reports `equivalence_cuda_*.json` in the same folder). What those two comparisons do not cover: no gene switched on in the 1 kb runs, the condensate model formed no protein bonds (attraction wells and motion only), and with 8 replicas a twofold difference in a rare count such as protein links would not be flagged. **Not done on a GPU:** any run longer than 4,000 steps, any other card, a model with pools or tethers. Always pass `--device-index` on a machine with more than one card.
- The interactive app still runs the NumPy engine. The fast engines are reached through Python and the long-run driver.
- Convergence in K has been checked on the models listed above with placeholder rates. Repeat `equivalence.py` (list `compiled:1` first) after the kinetic rates are calibrated, because the admissible K depends on the fastest rate.
