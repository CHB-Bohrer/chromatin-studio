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

- **K = 1** is the reference scheme with the motion computed by a different kernel. It is statistically equivalent to the NumPy engine and not trajectory-identical: the two draw their Gaussian noise from different streams.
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

All of this was run on 2026-12-25 on a 4-core cloud CPU (one core per run); none of it is a comparison with experiments.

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

No observable is beyond the threshold in any row. The `coarse_1kb` comparison has the fewest replicas because the NumPy engine needs 34 ms per step there; its largest values are loop size (K = 16, z = +3.0) and protein mobility (z = −2.0 to −2.5 at all three K, with 6% more bound HP1 in the same runs).

Reaction interval against K = 1 on the compiled engine, which is cheap enough for more replicas:

| Model | Replicas × steps | K = 4 | K = 16 | K = 64 |
| --- | --- | --- | --- | --- |
| `coarse_1kb` | 24 × 6,000 | largest \|z\| 1.8 | 1.9 | 2.8: bound HP1 +4%, bound p300 +8%, protein mobility −3% |
| `epigenetic` | 48 × 8,000 | 2.1 | 2.2 | 1.1 |
| hybrid pool | 48 × 8,000 | 1.4 | 1.0 | 2.8: protein mobility +9%, pooled molecules −4% |

With the placeholder rates of these models, K = 4 and K = 16 cannot be told apart from K = 1 at a precision of a few percent. At K = 64 the shifts in protein binding and mobility point the same way in two models; use at most 16 until this is repeated with calibrated rates. `suggest_reaction_interval` gives 4 for `coarse_1kb`, which is the conservative choice.

## Speed

`coarse_1kb` (2,000 beads with 10,000 nucleosome sites, 72 proteins, cohesin, one gene), one cloud CPU core per run (Xeon 2.3 GHz) with four runs side by side, averaged over the equivalence runs above:

| Engine | ms per step | One hour of polymer time (2.6×10⁸ steps at the provisional 3.40 ms per unit, which is preliminary) |
| --- | --- | --- |
| NumPy | 26–34 | 80–100 days |
| compiled, K = 1 | 10–11 | about 32 days |
| compiled, K = 4 | 2.9–3.1 | about 9 days |
| compiled, K = 16 | 1.2 | about 4 days |
| compiled, K = 64 (not recommended, see above) | 0.8 | about 2.5 days |
| OpenMM coupled, CPU platform, K = 25 | 6–10 | slower than the compiled engine on a CPU |
| OpenMM coupled, CUDA (RTX 2060), K = 1 / 4 / 16 / 64 | 11.7 / 3.7 / 1.2 / 0.57 (one run of 3,200 steps each) | about 36 / 11 / 3.7 / 1.8 days; K = 64 not recommended |

Where the time goes in the compiled engine: the motion costs 0.3–0.7 ms per step (more as H3K9me3 spreads and more beads attract each other); one reaction step costs 6–8 ms in Python (marks 3.4, binding 2.1, the substep rule 1.3, the rest under 1) and is paid once per K steps. The NumPy engine spends about 21 ms per step on the motion and 6 ms on reactions.

The hour estimates use a clock that is not an accepted calibration (range 1.9–4.7 ms per unit, preliminary) and convert polymer time only; protein and transcription rates are not in seconds. For ~2,000 particles a compiled CPU loop is as fast as the GPU: the device needs 0.33–0.77 ms per step on the RTX 2060 against 0.3–0.7 ms for the compiled loop on a cloud core, and in both the Python reaction step (8–11 ms per call on that PC, 6–8 ms in the cloud) takes most of the time up to K = 16. A GPU is expected to matter for much larger systems, which is untested.

## Limits and open items

- The compiled engine uses one CPU thread. Run independent replicas on the other cores.
- The reaction step is still Python and now takes most of the time at small K. `coarse_1kb`: about 6 ms per reaction step (marks 3.4, binding 2.1, the rest under 1).
- Exactness of a compiled-engine checkpoint across different machines is not claimed (compiled code and math libraries can differ in the last digit).
- **GPU:** One check has run on a GPU (2026-12-25, RTX 2060, CUDA, mixed precision, OpenMM 8.6.1 development build, source commit f83d763; one run of `tools/fast_engine/gpu_check.py` while another job used the second GPU of the same PC). Forces: largest relative difference from the reference forces 7.9×10⁻⁶ over all 15 presets (`phase_separation`; `coarse_1kb` 2.6×10⁻⁶), as expected in mixed precision. Restart: identical in the one test. Speed: the table above; the link interaction group made every interval slower (by 5–27%), so it stays off on CUDA. The report is in the run folders (`local_scratch`, `fast-engine/gpu_check_2060.json`), not in the repository. **Not done on a GPU:** a statistical comparison with the NumPy engine (`equivalence.py --engines numpy openmm-coupled:1:CUDA ... --device-index N`), any run longer than 3,200 steps, any other card.
- The interactive app still runs the NumPy engine. The fast engines are reached through Python and the long-run driver.
- Convergence in K has been checked on the models listed above with placeholder rates. Repeat `equivalence.py` (list `compiled:1` first) after the kinetic rates are calibrated, because the admissible K depends on the fastest rate.
