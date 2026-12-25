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
7. **Hours of real time at 1 kb**: the compiled engine and exact restart (Section 8) bring one hour of polymer time to days on one CPU core. Next: speed up the Python reaction step (now the largest cost on the CPU and on the GPU alike), compare the OpenMM coupled engine's statistics on a GPU, and repeat the reaction-interval check once the rates are calibrated.
8. **Choose the core and the environment for cross-region work.** The default 3 $k_BT$ core lets strands cross freely and one chain in a sphere distorts separations beyond a few tens of kb (Section 10). The alternatives are a higher core, which means refitting chain statistics and the clock, and more simulated environment around the region of interest (more chain, or free beads as filler, which worked in the one case tried). Both are the owner's choice. The long scales of the two trust studies (6 million steps; chains to 4,000 beads) then decide how much is needed.
9. **Influence between a gene and its enhancers.** Run the paired readout on `coarse_1kb` with full chemistry: switch each enhancer off and read the change at every gene, with replicates on the PC (the reference engine takes about 20 ms per step on the cloud machine; the fast engines of Section 8 have not been tried with it).
10. **New biology when a question needs it**: more molecular species and phase separation (a stated goal), emergent bodies, RNA chains, polymerase traffic, mechanochemical remodeling.

Engineering items also remain: running the fast engines from the app, packaging the web assets so the app installs without a source checkout, and choosing a software licence.
