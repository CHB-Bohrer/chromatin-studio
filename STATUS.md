# Status

**Project:** Chromatin Studio. A local visual builder and simulator for chromatin, reacting proteins, histone marks, cohesin and transcription.
**Updated:** 2026-12-25 (application 0.10.0)

This is the short front page. The detailed record is [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md); read it before substantive work.

## Where things stand
- One scale for new work: **1 kb per bead**, Jusuf et al. 2026 polymer and loop extrusion as the baseline. Default model `coarse_1kb`: every bead holds 5 nucleosome sites (occupancy, marks, bound factors per site); forces on beads, reactions on sites. 200 bp models are kept only as the calibration reference; 10 kb only for earlier results (owner, 2026-12-05).
- Reduced units. 1 kb clock (70k-bead source geometry, done 2026-12-06): 21.3 nm per bead and 3.40 ms per unit (range 1.9–4.0 ms: the two Fbn2 acquisition halves differ 1.5x in MSD; each fits well alone). `KB1_CLOCK`, needs review. Protein rates not yet moved to seconds (owner's choice pending: physical diffusion or cheaper search).
- Bead interior: calibrated tables (capture and release per count class of site kinds) for all three `coarse_1kb` factors (HP1-like reader, Sox2-like TF, p300), held-out residence error 3–6% against 33–39% for the plain per-site rule; spreading factor 1.72. Affinities from Kilic 2015, Chen 2014, Ferrie 2023 (some magnitudes assumed). Method and tests in paper Section 11.6.1.
- Component studies (run at 200 bp): `nucleosome_tf_kinetics` 26/28 checks, `tf_binding` (Sox2) 13/15, HP1α density yes / competition no; `fbn2_cohesin` not run. **Influence between regions** (new, 1 kb): paired-run readout `python -m chromatin_studio.influence`; `region_influence` 4/4 (12 of 14 CTCF deletions found at their own site, 0 control entries pass). Trust tests: `strand_crossing` 3/3 (default 3 kT core: about 12 crossings per kb per second with the provisional clock; none at 10 kT); `environment_size` 7/10 (a 2 Mb chain alone in its sphere is undistorted only to about 34 kb; 100 kb needs about 8,800 beads).
- Software paper in `docs/paper/` (rewritten for 1 kb, prior work in Section 1.5, calibration route in Section 11), Evidence view, narrated tutorial (21 chapters, still at 200 bp).

## Last session
- 2026-12-25 (cloud session, CPU only): influence readout (`influence.py`), strand-crossing counter (`topology.py`), three component studies run at their standard scale, paper Section 10 extended; Evidence view heat maps for the matrices (auto). 351 Python tests pass (8 skipped), 86 interface tests pass. The study reports carry a "code changed since the run" flag (figure helper and labels only, no `simulate()`); details in PROJECT_STATUS.md.

## Next
- [ask] Move coarse_1kb proteins to real units (residences from the literature, on-rates to bound fractions); physical diffusion needs ~5x smaller dt.
- [ask] Calibrate first in mouse ES cells with Sox2 (owner, 2026-12-06): Fbn2 clock, Sox2 tracking, Zuin 2022 Sox2 enhancer data and mESC Micro-C from one cell type; a human line follows. Pick the Sox2 data sets.
- [auto] Fit the Sox2 and p300 association hazards to their own data (the tables depend on it); competing factors inside one bead.
- [ask] Rerun the HP1α study at 1 kb, with and without facilitated dissociation; sweep cohesin residence 4.5–22 min at the accepted clock and run `fbn2_cohesin`.
- [ask] On the PC: rerun `strand_crossing`, `environment_size` and `region_influence` from the merged code (clean provenance, Evidence folder), then their `long` scales and an enhancer-to-gene influence scan on `coarse_1kb`.
- [auto] Give `phase_separation` a smaller dt so it does not need 50 sub-steps per step.
- [auto] Update the tutorial to open on the 1 kb default model: retake the captures (first the chapter 21 Learn view, which contradicts its note), with a narrower window or browser zoom so interface text is legible in the video.

## Waiting on the owner
- Cross-region work: keep the 3 kT core of Jusuf 2026 (strands cross freely) or raise it to about 10 kT (no crossing, but chain statistics and clock must be refitted)? And how much chromatin to simulate around a 2 Mb region of interest (more chain, or free beads as filler)?
- Which Sox2 data sets to use (tracking, nucleosome binding).
- The PC has two GPUs since 2026-12-24 and the owner wants them used ("get the GPUs in use"): which long run goes first (cohesin sweep, HP1α at 1 kb, the Sox2 calibration)? Until that is answered, note both cards from `nvidia-smi` in docs/DEVELOPMENT.md and run only the `[auto]` steps above. `<Dropbox>\Projects\chromatin-studio` (`data_dir`, `documents_dir`) did not exist on 2026-12-24; the required locations do.
- Branch `calib/more-combinations` is 6 commits ahead of `main` (2026-12-10 to 12-18: contact validation, segment free energies, reservoir factorial, pool parity figure) and is not described here or in PROJECT_STATUS.md: merge it, or say what it still needs.

## Paths
Paths come from `local_paths.yaml` (gitignored; template `local_paths.example.yaml`); to relocate Dropbox folders, edit that file and run `python tools/paths.py --check`.

## Where to look
- [AGENTS.md](AGENTS.md): rules and scientific distinctions. [CONTRACT.md](CONTRACT.md): configuration, API and reaction semantics.
- [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md), [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md), [docs/COMPONENT_STUDIES.md](docs/COMPONENT_STUDIES.md), [docs/JUSUF2026.md](docs/JUSUF2026.md).
- `chromatin_studio/`: the engine and server. `docs/paper/`: the software paper. `tutorial/`: the guided tour. `tools/bead_interior_cost.py`: cost of the bead interior.
