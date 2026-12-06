# Status

**Project:** Chromatin Studio. A local visual builder and simulator for chromatin, reacting proteins, histone marks, cohesin and transcription.
**Updated:** 2026-12-05 (application 0.10.0)

This is the short front page. The detailed record is [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md); read it before substantive work.

## Where things stand
- One scale for new work: **1 kb per bead**, Jusuf et al. 2026 polymer and loop extrusion as the baseline. Default model `coarse_1kb`: every bead holds 5 nucleosome sites (occupancy, marks, bound factors per site); forces on beads, reactions on sites. 200 bp models are kept only as the calibration reference; 10 kb only for earlier results (owner, 2026-12-05).
- Reduced units. 1 kb clock fitted (47.1 nm, 0.0755 s per unit) but box-limited; the 70k-bead source-geometry fit is set up and not yet run.
- Bead-interior rules (per-site hazard at a 1 kb bead, attraction and spreading weights, remodeler sharing) are assumptions until calibrated against the 200 bp reference. Cost: 5 sites per bead add about 10% per step.
- Component studies (run at 200 bp): `nucleosome_tf_kinetics` 26/28 checks, `tf_binding` (Sox2) 13/15, HP1α density yes / competition no; `fbn2_cohesin` not run.
- Software paper in `docs/paper/` (rewritten for 1 kb, prior work in Section 1.5, calibration route in Section 11), Evidence view, narrated tutorial (21 chapters, still at 200 bp).

## Last session
- 2026-12-05: bead interior (`nucleosomes_per_bead`), summed and fraction-weighted mark attraction, optional facilitated dissociation, `coarse_1kb` default preset, presets grouped main/reference; paper updated from the owner's margin notes; 296 tests pass, all earlier presets replay exactly.
- 2026-12-01: review of the 1 kb clock fit and the 3D comparison; study scale `matched_volume`.

## Next
- [ask] Start the 70k-bead clock fit (dt 0.004, two trajectories, ~20–43 h GPU) on Home_PC. Owner's paper note authorizes it ("do whatever is needed"); start it as soon as the PC is reachable.
- [ask] Calibrate first in mouse ES cells with Sox2 (owner, 2026-12-06): Fbn2 clock, Sox2 tracking, Zuin 2022 Sox2 enhancer data and mESC Micro-C from one cell type; a human line follows. Pick the Sox2 data sets.
- [ask] Calibrate per-site binding at a 1 kb bead against the 200 bp reference for one factor.
- [ask] Rerun the HP1α study at 1 kb, with and without facilitated dissociation.
- [ask] Calibrate attraction and spreading weights against the 200 bp reference.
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
