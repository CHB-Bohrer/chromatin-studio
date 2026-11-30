# Status

**Project:** Chromatin Studio. A local visual builder and simulator for chromatin, reacting proteins, histone marks, cohesin and transcription.
**Updated:** 2026-11-30 (application 0.10.0)

This is the short front page. The detailed record is [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md); read it before substantive work.

## Where things stand
- Working research prototype in reduced units. No accepted empirical length/time fit yet.
- New: preset `jusuf2026_1kb` with the Jusuf et al. 2026 polymer and extrusion parameters at 1 kb per bead ([mapping](docs/JUSUF2026.md)), and leaky CTCF barriers (`stall_probability`). Its 1D extrusion reproduces the source model's CTCF looping probabilities to 0.004.
- Component studies: `nucleosome_tf_kinetics` 26 of 28 checks pass, `tf_binding` (Sox2) 13 of 15; `hp1_mark_density` was redesigned; `fbn2_cohesin` has not run; `resolution_jusuf2026` (1 kb vs 200 bp) has its lattice result, the 3D run is in progress.
- Software paper in `docs/paper/`, Evidence view in the app, narrated tutorial in `tutorial/`.
- Not done: production calibration (200 bp clock scan running separately; no 1 kb clock), full-model GPU validation, a 20 Mb nucleosome-resolution run, a complete published-figure reproduction.

## Last session
- 2026-11-30: Jusuf 2026 preset at 1 kb, optional barrier capture probability, study `resolution_jusuf2026`, docs/JUSUF2026.md. The 200 bp model costs about 6.6 times more CPU per extruder lifetime on the study window (smoke measurement).

## Next
- [ask] Analyze the standard `resolution_jusuf2026` 3D run and decide whether 1 kb Jusuf mechanics become the default for large models.
- [ask] Fit a 1 kb clock (bare `jusuf2026_1kb` polymer against the Fbn2 RAD21-depleted MSD, as the source did).
- [auto] Read the Jusuf 2026 Supplementary Methods and record their nm and seconds per unit in docs/JUSUF2026.md.
- [ask] Add one HP1α hazard near 0.8 and a Sox2 hazard near 0.235 (a few runs each) to confirm the interpolations.
- [ask] Test a facilitated-dissociation rule for HP1α competition as a separate, optional mechanism.
- [ask] Run `fbn2_cohesin` overnight.
- [ask] Run the Node interface tests on a machine with Node.js.

## Waiting on the owner
- Where long runs should go (question in the Jusuf thread), and go-ahead for the runs above (run data lives outside the repository; see `LOCAL_DATA.md`).

## Where to look
- [AGENTS.md](AGENTS.md): rules and scientific distinctions. [CONTRACT.md](CONTRACT.md): configuration, API and reaction semantics.
- [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md), [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md), [docs/COMPONENT_STUDIES.md](docs/COMPONENT_STUDIES.md), [docs/JUSUF2026.md](docs/JUSUF2026.md).
- `chromatin_studio/`: the engine and server. `docs/paper/`: the software paper. `tutorial/`: the guided tour.
