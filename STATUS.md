# Status

**Project:** Chromatin Studio. A local visual builder and simulator for chromatin, reacting proteins, histone marks, cohesin and transcription.
**Updated:** 2026-12-06 (application 0.10.0)

This is the short front page. The detailed record is [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md); read it before substantive work.

## Where things stand
- One scale for new work: **1 kb per bead**, Jusuf et al. 2026 polymer and loop extrusion as the baseline. Default model `coarse_1kb`: every bead holds 5 nucleosome sites (occupancy, marks, bound factors per site); forces on beads, reactions on sites. 200 bp models are kept only as the calibration reference; 10 kb only for earlier results (owner, 2026-12-05).
- Reduced units. 70k-bead source-geometry clock, partial (108k units per seed): 20.97 nm per bead, 0.00376 s per unit; holdout fails so far. The run is resuming on Home_PC's GPU (resume tooling in `tools/calibration/jusuf2026-clock/`).
- Bead interior: first calibration (2026-12-06, `tools/calibration/bead-interior/`). Reader residence depends mostly on the count of marked sites; a count lookup or Markov lumping matches the nucleosome reference to 5%, the engine's sum rule to 15%. The engine's 1/K spreading weight spreads about 1.7x too slowly. Both corrections are in the engine as options (`bead_rate_table`, `interior_spread_factor`) and on in `coarse_1kb`.
- Component studies (run at 200 bp): `nucleosome_tf_kinetics` 26/28 checks, `tf_binding` (Sox2) 13/15, HP1α density yes / competition no; `fbn2_cohesin` not run.
- Software paper in `docs/paper/` (rewritten for 1 kb, prior work in Section 1.5, calibration route in Section 11), Evidence view, narrated tutorial (21 chapters, still at 200 bp).

## Last session
- 2026-12-06: bead-interior calibration (four methods, 243 site patterns, Kilic 2015 arrays, spreading); 70k clock run resumed after a GPU crash, partial result in Section 11.
- 2026-12-05: bead interior (`nucleosomes_per_bead`), summed and fraction-weighted mark attraction, optional facilitated dissociation, `coarse_1kb` default preset, presets grouped main/reference; paper updated from the owner's margin notes; 296 tests pass, all earlier presets replay exactly.
- 2026-12-01: review of the 1 kb clock fit and the 3D comparison; study scale `matched_volume`.

## Next
- [auto] Finish the 70k clock run (resumed 2026-12-06), analyse the chained segments.
- [ask] Calibrate first in mouse ES cells with Sox2 (owner, 2026-12-06): Fbn2 clock, Sox2 tracking, Zuin 2022 Sox2 enhancer data and mESC Micro-C from one cell type; a human line follows. Pick the Sox2 data sets.
- [auto] Calibrate the bead table for the `coarse_1kb` reader's own affinities and for TFs (two marks, competing factors).
- [ask] Rerun the HP1α study at 1 kb, with and without facilitated dissociation.
- [ask] Sweep cohesin residence 4.5–22 min at the accepted clock; run `fbn2_cohesin`.
- [auto] Watch tutorial chapter 21 at 1× and check readability of its captions.
- [auto] Give `phase_separation` a smaller dt so it does not need 50 sub-steps per step.
- [auto] Update the tutorial to open on the 1 kb default model.

## Waiting on the owner
- Which Sox2 data sets to use (tracking, nucleosome binding).

## Where to look
- [AGENTS.md](AGENTS.md): rules and scientific distinctions. [CONTRACT.md](CONTRACT.md): configuration, API and reaction semantics.
- [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md), [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md), [docs/COMPONENT_STUDIES.md](docs/COMPONENT_STUDIES.md), [docs/JUSUF2026.md](docs/JUSUF2026.md).
- `chromatin_studio/`: the engine and server. `docs/paper/`: the software paper. `tutorial/`: the guided tour. `tools/bead_interior_cost.py`: cost of the bead interior.
