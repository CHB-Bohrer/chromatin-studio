<!--
Section: Roadmap
Update when: docs/PROJECT_STATUS.md "Next milestones" or a "Next concrete step" changes.
Sources: docs/PROJECT_STATUS.md, docs/JUSUF2026.md.
-->

# Roadmap

The next concrete steps, in the order the project status proposes them:

1. **Finish the resolution question.** Analyse the 3D 1 kb versus 200 bp comparison and the 1 kb clock fit (Sections 10 and 11), review the cohesin residence time, and decide the default resolution with the owner.
2. **Confirm the interpolated fits.** Run HP1α at a hazard near 0.8 and Sox2 at a hazard near 0.235.
3. **Test a missing mechanism.** Add competitor-facilitated dissociation as an optional rule and see if it fixes the HP1α competition miss.
4. **Run the cohesin–Fbn2 study** overnight.
5. **Accept or revise the polymer calibration** (Section 11).
6. **Calibrate biological mechanisms one at a time**: protein mobility and residence, transcription, marks, before combining them.
7. **GPU and cluster performance**: move the chemistry bottlenecks to the device, with parity checks.
8. **Larger nucleosome-resolution systems**, with demonstrated memory and speed scaling.
9. **New biology when a question needs it**: more molecular species and phase separation (a stated goal), emergent bodies, RNA chains, polymerase traffic, mechanochemical remodeling.

Engineering items also remain: exact restart checkpoints, packaging the web assets so the app installs without a source checkout, and choosing a software licence.
