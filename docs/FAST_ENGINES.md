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
- Reversible links (protein to chromatin, protein to protein, cohesin) keep their harmonic law. In the OpenMM engine they are a pair force with a cutoff where the spring energy is 30 kT (`link_energy`); the host checks every link at each reaction step and stops the run if one is beyond the cutoff, so a link is never silently lost. The compiled engine has no cutoff.
- Both engines are still **operator split** and are **not an exact global Gillespie process**. Neither adds a physical clock: all times are reduced units.

**Not supported by the fast engines:** nothing in the model is refused. Individual RNA records and promoter paths run in the reaction step as before.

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
| OpenMM coupled, CUDA | **not yet measured**; `tools/fast_engine/gpu_check.py` reports it | pending on GPU hardware |

Save-run exports and cluster bundles remain what they were: fresh starts with recorded seeds, not checkpoints. Load only checkpoint files you wrote yourself; the loader builds only this package's simulation classes, NumPy arrays and plain containers, but a checkpoint is still a program state.

## Evidence (numerical checks of one implementation against another)

All of this was run on 2026-12-25 on a 4-core cloud CPU (one core per run); none of it is a comparison with experiments.

- **Forces.** Compiled kernel against the reference engine's own force routine at the same state: largest relative difference 2e-15 over all 15 presets, and with reservoir pools, hybrid pools and lamina tethers. OpenMM coupled engine on the Reference platform: at most 3e-15 over all 15 presets. Both are in the test suite.
- **Pair lists never miss a pair.** The same noise with list margins and with a rebuild at every substep gives the same trajectory to 2e-15 after 60 steps (three presets in the tests, six measured).
- **Substep rule.** `fast_substeps` equals `Simulation.integration_substeps` on every preset.
- **Same statistics.** `tools/fast_engine/equivalence.py`, replica means of time-averaged observables after burn-in against the NumPy engine; every engine starts replica r from the same initial state. Results are in the table below.

EQUIVALENCE_TABLE

## Speed

SPEED_TABLE

## Limits and open items

- The compiled engine uses one CPU thread. Run independent replicas on the other cores.
- The reaction step is still Python and now takes most of the time at small K. `coarse_1kb`: about 6 ms per reaction step (marks 3.4, binding 2.1, the rest under 1).
- Exactness of a compiled-engine checkpoint across different machines is not claimed (compiled code and math libraries can differ in the last digit).
- **GPU:** the OpenMM coupled engine has run only on OpenMM's Reference and CPU platforms. No GPU speed and no GPU result exists yet. Run `python tools/fast_engine/gpu_check.py --platform CUDA --out <file>` on the GPU machine; it compares forces on every preset, tests the restart and times the 1 kb model.
- The interactive app still runs the NumPy engine. The fast engines are reached through Python and the long-run driver.
- Convergence in K has been checked on the models listed above with placeholder rates. Repeat `equivalence.py` (list `compiled:1` first) after the kinetic rates are calibrated, because the admissible K depends on the fastest rate.
