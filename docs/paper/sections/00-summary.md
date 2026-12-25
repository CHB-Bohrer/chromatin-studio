<!--
Section: Summary (front page)
Update when: the headline capabilities, the version, or the main validation results change.
Sources: docs/PROJECT_STATUS.md (top), status.json, pyproject.toml (version).
-->

# Summary {.unnumbered}

::: {.box}
**Chromatin Studio in one paragraph.** Chromatin Studio simulates a stretch of chromatin inside a cell nucleus, the proteins that diffuse around it and stick to it, and the genes on it that switch on and make RNA. The main model uses **one bead per 1 kb of DNA**, with the polymer and loop-extrusion settings of Jusuf et al. (2026) as its baseline. Each 1 kb bead moves as one particle in 3D but carries a **nucleosome-level interior**: five nucleosome sites, each with its own occupancy, histone marks and bound factors (Section 4). You build a model in a web page, press run, and watch it in 3D and along the genome. Every mechanism (bending, protein binding, marks, nucleosomes, cohesin loops, the nuclear envelope, transcription) can be switched off, so you can ask what each one does. Times and lengths are still in **reduced units**: the code works and is tested, single mechanisms match theory and several experiments, and a first clock for the 1 kb polymer has been fitted (about 47 nm and 0.076 s per unit), but that clock is limited by the size of the simulated box and has not been accepted. Finishing it is the top priority (Section 11).
:::

**What is in this document.** Section 1 explains the goal, the 1 kb design and where the same idea has been used before. Sections 2 to 7 describe each mechanism: what it represents, the rule the code follows, and what it deliberately leaves out. Section 8 explains how time is advanced and what the model costs to run. Section 9 shows the interface. Sections 10 and 11 report what has been checked against theory, against experiments and against live-cell polymer data, and how the 1 kb model will be calibrated. Sections 12 and 13 list the limits and the plan. The appendix maps each section to the code it describes.

**Key results so far.**

- The engine matches closed-form answers for nucleosome turnover, promoter bursting (the telegraph model), cohesin stepping, free diffusion and a worm-like chain (all within about 1%).
- Using measured on- and off-rate changes as inputs, the model predicts the measured nucleosome-versus-DNA affinity ratios for four yeast transcription factors, **but only if** nucleosomes are allowed to slow the factor's release. Matching human factors is planned (Section 13).
- Rebinding among neighbouring marked nucleosomes, with one tuned hazard, reproduces how HP1α residence grows with H3K9me3 density up to 50%. This was run with one nucleosome per bead. The 1 kb model keeps each nucleosome's mark and the reader's site, so the same rebinding can act inside a bead; the study still has to be rerun at 1 kb to show it (Section 13).
- A 1 kb clock fitted to live-cell Fbn2 tracking gives 47.1 nm and 0.0755 s per reduced unit. The local chain matches the source's 21 nm per kb, but the 2 Mb test box is too small for the 515 kb probe pair, so the fit must be repeated in the source's full geometry before it is accepted.
- Tracking five nucleosome sites inside every 1 kb bead adds about 10% to the cost of a step on the CPU engine; the 3D motion dominates (Section 8).
- At one nucleosome per bead, nucleosome geometry plus a fit to live-cell nucleosome motion gives about 13 nm and 13 µs per reduced unit (also *needs review*). The two clocks disagree by about 10× where they overlap, so switching resolutions still needs a jointly calibrated coarse model.
- **Influence between regions can be measured** (Section 10). Paired runs start from one equilibrated state, one per perturbation, with an untouched control arm and a false-discovery rate. Deleting each of the 14 CTCF sites of the 2 Mb loop-extrusion model in turn changes cohesin at the deleted site for 12 of them and loop coverage mostly within 100 kb; 0 control entries pass. Two trust tests bound what such results mean: with the default 3 $k_BT$ core a kilobase of chain is crossed about 12 times per second (provisional clock; none at 10 $k_BT$ in the same run), and a 2 Mb chain alone in its sphere matches a 70 Mb chain only up to about 34 kb.

**Reading guide.** Boxes like the one above give the short version of a section. Text marked **[Assumption]** is a modelling choice without a measurement behind it. Text marked **[Unverified]** is something this document states that has not been checked against a run or the code in detail. Numbers come from `docs/PROJECT_STATUS.md` unless another source is named.
