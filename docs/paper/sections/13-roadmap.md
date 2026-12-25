<!--
Section: Roadmap
Update when: docs/PROJECT_STATUS.md "Next milestones" or a "Next concrete step" changes.
Sources: docs/PROJECT_STATUS.md, docs/JUSUF2026.md.
-->

# Roadmap

The project now works at 1 kb per bead, with nucleosome-level state inside each bead (owner, 2026-12-05). The next concrete steps:

1. **Finish the polymer clock.** Run the 70,000-bead fit in the source geometry on the project's GPU (about 20–43 hours), then check the 21 nm length and cohesin's 550 bp/s in seconds (Section 11).
2. **Calibrate binding inside a 1 kb bead.** For one human transcription factor, set site-level rates from single-molecule data and fit the 1 kb per-site hazard against the 200 bp reference (Section 11, tiers 1 and 2).
3. **Rerun the HP1α study at 1 kb.** Show whether rebinding among marked nucleosomes still explains the density effect when five nucleosomes share a bead, and test facilitated dissociation (now available as an option) against the competition result.
4. **Calibrate the attraction and spreading weights** against the 200 bp reference, then nucleosome turnover and remodeling.
5. **Human factors for the nucleosome study.** Replace or extend the four yeast factors of Experiment 1 with human ones, once a data set with matched kinetics is chosen.
6. **Run the cohesin–Fbn2 study** with the accepted clock.
7. **Hours of real time at 1 kb**: the compiled engine and exact restart (Section 8) bring one hour of polymer time to days on one CPU core. Next: compare the engines over many cohesin lifetimes, so that loop size and chain size are tested and not only the fast observables (Section 8); move the binding and mark steps of the Python reaction step into compiled code (it is now the largest cost on the CPU and on the GPU alike); and repeat the reaction-interval check once the rates are calibrated.
8. **Run the cross-region studies at research scale.** Decided by the owner (2026-12-25): the 3 $k_BT$ core and the fitted clock stay; a region of interest gets surroundings (more chain, or filler beads in a larger sphere, `surroundings.py`); key cross-region results are repeated once at 10 $k_BT$ as a check. The three studies of Section 10 have a `research` scale sized from relaxation times (about 600 core-hours on the compiled CPU engine in total, to be timed on the first case). Their reports grade themselves; until those runs are in, the Section 10 numbers are preliminary. The sizing law for separations inside a long chain is itself being measured and the scale's run lengths will follow it.
9. **Influence between a gene and its enhancers.** Run the paired readout on `coarse_1kb` with full chemistry: switch each enhancer off and read the change at every gene, with replicates on the PC (the reference engine takes about 20 ms per step on the cloud machine; the fast engines of Section 8 have not been tried with it).
10. **New biology when a question needs it**: more molecular species and phase separation (a stated goal), emergent bodies, RNA chains, polymerase traffic, mechanochemical remodeling.

Engineering items also remain: running the fast engines from the app, packaging the web assets so the app installs without a source checkout, and choosing a software licence.
