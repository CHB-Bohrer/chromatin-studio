# Status

**Project:** Chromatin Studio. A local visual builder and simulator for chromatin, reacting proteins, histone marks, cohesin and transcription.
**Updated:** 2026-12-25 (application 0.10.0)

This is the short front page. The detailed record is [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md); read it before substantive work.

## Where things stand
- One scale for new work: **1 kb per bead**, Jusuf et al. 2026 polymer and loop extrusion as the baseline. Default model `coarse_1kb`: every bead holds 5 nucleosome sites; forces on beads, reactions on sites. 200 bp models are the calibration reference only (owner, 2026-12-05).
- Reduced units. 1 kb clock: 21.3 nm per bead and 3.40 ms per unit (range 1.9–4.0 ms), `KB1_CLOCK`, needs review. Protein rates not yet in seconds.
- **Long runs (new 2026-12-25).** Compiled CPU engine and an OpenMM engine for the complete model, exact restart checkpoints and a resumable driver: `python -m chromatin_studio.longrun --preset coarse_1kb --steps N --reaction-interval 4 --out <folder>` ([docs/FAST_ENGINES.md](docs/FAST_ENGINES.md)). `coarse_1kb` on one cloud core: NumPy 26–34 ms per step, compiled 3 ms (reactions every 4 steps) or 1.2 ms (every 16). One hour of polymer time: 80–100 days before, now about 9 or 4 days. Same statistics as the NumPy engine on seven models; a continued run is bit-identical to an uninterrupted one. GPU (RTX 2060, one check): forces and restart agree, 1.2 ms per step at 16, **no faster than the CPU engine**; the Python reaction step limits both.
- Bead interior: calibrated capture and release tables for the three `coarse_1kb` factors, held-out residence error 3–6%; spreading factor 1.72 (paper Section 11.6.1).
- Component studies (run at 200 bp): `nucleosome_tf_kinetics` 26/28 checks, `tf_binding` (Sox2) 13/15, HP1α density yes / competition no; `fbn2_cohesin` not run. **Influence between regions** (new, 1 kb): paired-run readout `python -m chromatin_studio.influence`; `region_influence` 4/4 (12 of 14 CTCF deletions found at their own site, 0 control entries pass). Trust tests: `strand_crossing` 3/3 (default 3 kT core: about 12 crossings per kb per second with the provisional clock; none at 10 kT); `environment_size` 7/10 (a 2 Mb chain alone in its sphere is undistorted only to about 34 kb; 100 kb needs about 8,800 beads).
- **Sox2 locus in mouse ES cells, end to end (new 2026-12-25;** [docs/SOX2_LOCUS.md](docs/SOX2_LOCUS.md)**).** Public data in `references/sox2/` and `references/zuin2022/`, preset `sox2_locus_1kb`, study `sox2_locus`; nothing fitted to the locus. First short run (cloud CPU, NumPy engine, 8 × 34 s): 4 of 9 checks pass; contact decay fails with and without cohesin; map, insulation and Sox2–SCR contact need longer runs; the 2 Mb chain's own sphere (249 nm) limits distances at 125 kb (`flank_kb` embeds the locus in 4 Mb). Zuin 2022 is an ectopic reporter, used for the contact-to-activity rule: the engine's linear gate fits worse than a sigmoidal one (AIC +38). The regulatory-steps rule is now an engine option (`contact_response: "steps"`; linear stays the default; uncalibrated).
- Software paper in `docs/paper/`, Evidence view, narrated tutorial (21 chapters, still at 200 bp).

## Last session
- 2026-12-25 (cloud; GPU check run on the PC by another session): fast engines, checkpoints, long-run driver, equivalence and GPU-check tools; 21 new tests; Python suite 346 passed, 8 skipped; 85 interface tests pass. Reaction interval checked with placeholder rates: 4 and 16 indistinguishable from 1, 64 shifts protein binding by 3–8%.
- 2026-12-25 (second cloud session, 4 CPU cores, no GPU): Sox2 locus pipeline built: reference data with provenance, locus model, comparison study, Zuin 2022 response fits, paper Section 11.7, pilot run; `python -m unittest discover -s tests` on the merged code: 356 tests OK, 18 skipped. (auto) added the `flank_kb` option and the report's self-checks (model against itself, window-average distance, sphere limit) after the pilot showed why they were needed.
- 2026-12-25 (third cloud session, CPU only): influence readout (`influence.py`), strand-crossing counter (`topology.py`), three component studies run at their standard scale, paper Section 10 extended; Evidence view heat maps for the matrices (auto). On the merged tree (fast engines and Sox2 locus included): 382 Python tests pass (8 skipped), 86 interface tests pass. The study reports carry a "code changed since the run" flag (figure helper and labels only, no `simulate()`); details in PROJECT_STATUS.md.

## Next
- [auto] On the GPU PC: compare statistics on CUDA (`tools/fast_engine/equivalence.py --engines numpy openmm-coupled:1:CUDA openmm-coupled:4:CUDA --device-index N`), install numba (`requirements-fast.txt`) and time `longrun`; record both in PROJECT_STATUS and FAST_ENGINES.
- [auto] Speed up the Python reaction step (6–8 ms per call: marks 3.4, binding 2.1, substep rule 1.3) without changing the NumPy engine's draws.
- [ask] Start a long `coarse_1kb` production run (which model, how long, which reaction interval); rerun `strand_crossing`, `environment_size` and `region_influence` there from the merged code (clean provenance, Evidence folder), then their `long` scales and an enhancer-to-gene influence scan.
- [ask] Move coarse_1kb proteins to real units; then repeat the reaction-interval check (`tools/fast_engine/equivalence.py`).
- [ask] Sox2 locus, long runs on the PC's CPU (requested from the home-PC thread 2026-12-25): `sox2_locus --scale standard` (16 runs of about 5 h), the same with `--set flank_kb=1000`, then `--scale dynamics`. A human line follows once this works. Also: rerun the HP1α study at 1 kb; sweep cohesin residence 4.5–22 min and run `fbn2_cohesin`.
- [auto] Sox2 locus: check the compiled engine against NumPy on the bare and cohesin cases, then use it for the long runs; after them vary the two numbers of the CTCF capture rule and run `extrusion_ep`. Run the steps rule on a model of the Zuin reporter domain to set its rates. No fit to the locus before the 1 kb contact excess is settled.
- [auto] Fit the Sox2 and p300 association hazards to their own data; competing factors inside one bead. Give `phase_separation` a smaller dt (it needs 50 sub-steps per step). Retake the tutorial captures on the 1 kb default (first the chapter 21 Learn view).

## Waiting on the owner
- Cross-region work: keep the 3 kT core of Jusuf 2026 (strands cross freely) or raise it to about 10 kT (no crossing, but chain statistics and clock must be refitted)? And how much chromatin to simulate around a 2 Mb region of interest (more chain, or free beads as filler)? Regulatory steps were added as an option on the AI sessions' own judgment, not the owner's choice (2026-12-25; picked over a Hill function): say if Hill is wanted instead, or if steps should become the default. How to give the Sox2 locus real surroundings beyond 4 Mb (engine limit 4,000 beads). Which long run goes first on the PC's two GPUs (cohesin sweep, HP1α at 1 kb, the Sox2 calibration, or a long `coarse_1kb` run).

## Paths
From `local_paths.yaml` (gitignored; template `local_paths.example.yaml`); to relocate Dropbox folders, edit it and run `python tools/paths.py --check`.

## Where to look
- [AGENTS.md](AGENTS.md): rules and scientific distinctions. [CONTRACT.md](CONTRACT.md): configuration, API and reaction semantics.
- [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md), [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md), [docs/FAST_ENGINES.md](docs/FAST_ENGINES.md), [docs/COMPONENT_STUDIES.md](docs/COMPONENT_STUDIES.md), [docs/JUSUF2026.md](docs/JUSUF2026.md). `chromatin_studio/`: the engine and server. `docs/paper/`: the software paper. `tutorial/`: the guided tour. `tools/fast_engine/`: engine equivalence and GPU checks.
