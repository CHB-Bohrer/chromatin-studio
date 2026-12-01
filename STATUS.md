# Status

**Project:** Chromatin Studio. A local visual builder and simulator for chromatin, reacting proteins, histone marks, cohesin and transcription.
**Updated:** 2026-12-01 (application 0.10.0)

This is the short front page. The detailed record is [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md); read it before substantive work.

## Where things stand
- Working research prototype in reduced units. No accepted empirical length/time fit yet.
- Three bead sizes: 200 bp (default, one nucleosome unit), 1 kb (`jusuf2026_1kb`, the Jusuf et al. 2026 polymer and loop-extrusion **baseline**; [mapping](docs/JUSUF2026.md)) and 10 kb (20 Mb presets). This project goes beyond the baseline with explicit TFs, coactivators, recruitment and transcription; phase separation and more species are goals.
- The 1D extrusion reproduces the source model's CTCF looping probabilities to 0.004, at 1 kb and at 200 bp. The 1 kb chain matches the source's 21 nm per bead locally. The one-unit preset's Fbn2 clock (47 nm, 0.076 s per unit) is set by its small sphere. The 3D 1 kb vs 200 bp slope check failed from unequal confinement volume; a `matched_volume` rerun is defined.
- Cohesin residence (~4.5 min implied vs ~22 min by FRAP) is to be swept as a range once the clock is fitted, not used as a test.
- Component studies: `nucleosome_tf_kinetics` 26/28 checks, `tf_binding` (Sox2) 13/15; `fbn2_cohesin` not run.
- Software paper in `docs/paper/`, Evidence view in the app, narrated tutorial (21 chapters) in `tutorial/`.

## Last session
- 2026-12-01: review of the 1 kb clock fit and the 3D comparison (Claude doc for the owner); study scale `matched_volume`; JUSUF2026.md, PROJECT_STATUS, paper Section 10.
- 2026-11-30: Jusuf 2026 preset at 1 kb, leaky CTCF barriers, study `resolution_jusuf2026`, docs/JUSUF2026.md with the source calibration (21 nm, 48 µs per step, 550 bp/s).
- 2026-11-30: README "Three resolutions" section, paper Sections 1, 11 and 13, Learn note, tutorial chapter 21 "Compare bead sizes with a published loop-extrusion baseline" (narrated on the owner's PC, rendered in the cloud). Barrier editor shows the CTCF capture probability (auto). Python tests 283 passed, Node UI tests 10/10.

## Next
- [ask] Run the 70k-bead clock fit in the source geometry (GPU, dt 0.004, ~32 h) and `resolution_jusuf2026 --scale matched_volume` (CPU, ~20 h) on Home_PC; then confirm 1 kb as the main scale.
- [ask] Sweep cohesin residence 4.5–22 min at the fitted clock; Fbn2 looping as a prediction.
- [ask] Then add the next mechanisms beyond the baseline (owner: "then we will look into adding everything else").
- [ask] Add one HP1α hazard near 0.8 and a Sox2 hazard near 0.235 (a few runs each) to confirm the interpolations.
- [ask] Test a facilitated-dissociation rule for HP1α competition as a separate, optional mechanism.
- [ask] Run `fbn2_cohesin` overnight.
- [auto] Watch tutorial chapter 21 at 1× and check readability of its captions.

## Waiting on the owner
- Go-ahead for the two runs above (asked 2026-12-01).

## Where to look
- [AGENTS.md](AGENTS.md): rules and scientific distinctions. [CONTRACT.md](CONTRACT.md): configuration, API and reaction semantics.
- [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md), [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md), [docs/COMPONENT_STUDIES.md](docs/COMPONENT_STUDIES.md), [docs/JUSUF2026.md](docs/JUSUF2026.md).
- `chromatin_studio/`: the engine and server. `docs/paper/`: the software paper. `tutorial/`: the guided tour.
