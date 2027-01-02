<!--
Section: Limitations
Update when: a limitation is removed, or a new one is discovered.
Sources: AGENTS.md "Scientific distinctions to preserve", README.md "What this version represents", docs/PROJECT_STATUS.md table.
-->

# Limitations

::: {.box}
**Short version.** The model is coarse, phenomenological and in reduced units. Read every result as "what these rules imply", not as a measured fact about cells.
:::

**Units and calibration.**

- No preset has an accepted physical clock. The 1 kb fit in the source's 70,000-bead geometry gives 3.40 ms per unit with a range of 1.9 to 4.7 ms, needs review and is preliminary: the 515 kb scale it was fitted on had not relaxed in the run, and the fitted time rises 14% from the first to the last quarter of the frames (Section 11).
- Association inputs are hazards per encounter, not molar $k_\text{on}$ or $K_d$.

**Physics and chemistry.**

- Soft repulsion lets chains pass through each other; topology is not preserved. Measured (Section 10): 0.039 crossings per bond per time unit at the default 3 $k_BT$ core, about 12 per kb per second with the provisional clock, and none at 10 $k_BT$ in the same run. Kinetics that depend on entanglement are not represented.
- One chain alone in a sphere, no periodic images (by decision). In a 2 Mb model, distances between loci fall 10% short of the large chain's beyond about 32 kb, contact frequencies are 10% too high from about 11 kb on, and distant loci touch with probability 2.0e-03, about 100 times the level at 1 Mb in the 70,000-bead chain (Section 10; research-grade sampling, measured against a three-frame reference that is itself preliminary). Two analytical checks of that study fail because their reference treats distant loci of one chain as independent points; the cause is given in Section 10 and the check has not been replaced.
- The soft core is bounded, so attraction between chromatin beads has a ceiling: above $\tfrac{\varepsilon}{2}(\sigma/R)^3$ (0.89 $k_BT$ at radius 1.5 in the 1 kb model, 0.38 at radius 2) a large group of attracting beads compacts without a limiting density. The engine reports such configurations and does not prevent them. The enhancer–promoter stickiness of the Jusuf 2026 model was above it: started together, its 11 sticky beads never separated in test runs (Section 2, preliminary). The presets now carry a capped well (0.3 $k_BT$) that is close to no stickiness, and the published depth is kept as `jusuf2026_1kb_published`. Strong attraction between chromatin beads, for enhancer–promoter pairs as for heterochromatin, therefore cannot be represented by deeper wells alone; it needs a harder core or explicit bridging proteins.
- Nucleosomes are on/off states on fixed sites inside 1 kb beads, with no wrapped DNA, histone identity, tails or histone pool. The sites have no positions of their own: a factor bound to one site is tethered to the centre of its bead.
- The rules that turn site states into bead-level forces and hazards (attraction weight, spreading weight, per-site binding at a 1 kb bead, shared remodeler rate) are coarse-graining assumptions until they are calibrated against the 200 bp reference.
- IDRs are coarse bead chains, not sequences. Speckles and nucleoli are imposed fields, not self-assembled condensates. Attraction-mode condensates form by themselves, but their well depths are illustrative and they do not yet bind chromatin. Large clusters alone are not evidence of phase separation.
- Unloaded cohesin reloads instantly, and there is no loading rate. Barriers can be leaky (a capture probability per CTCF site).
- Transcription has no free polymerase pool, no polymerase traffic or backtracking, no introns, and RNA is a point particle with no forces or protein binding.
- Tethers are anchor springs, with no lamina, pores or membrane mechanics.
- Many couplings (enhancer contact gates, mark gates, stiffness changes during transcription, body responses) are configurable hypotheses, not fitted laws.

**Numerics.**

- Reaction families and mechanics are operator split; the full model is not an exact stochastic simulation. Check key results at smaller $\Delta t$.
- Saved runs and cluster bundles are not exact restart checkpoints; event logs and summaries are bounded. Exact restart exists as a separate checkpoint file for long runs (Section 8), established for the NumPy and compiled engines; on a GPU it was identical in one test only.
- The fast engines batch the reactions every $K$ steps. Results at $K > 1$ need the same convergence check as the time step. The engine that puts the forces on the GPU has been checked on one GPU only (forces, one restart, and replica statistics on two models in short runs); for the 2,000-bead default it is no faster than the compiled CPU engine, because the reaction step in Python takes most of the time. The app itself still uses the NumPy engine.

**Scale and speed.**

- Size is not capped, but the CPU engine takes about 220 ms per step at 50,000 beads with full chemistry, and each live frame of a large model is several megabytes, so the 3D view does not yet thin what it draws.
- The GPU speeds up bare polymers and one-bead proteins that interact only through attraction-mode wells. Models with any other chemistry run on the CPU.

**Validation.**

- **Most results are preliminary.** By the research-grade standard of Section 10, 9 of the 30 simulation results here are research grade and 21 are preliminary: too few replicas, a run shorter than the chain's relaxation time, or a relaxation time that was never measured. A preliminary number is not a conclusion and nothing should be fitted to it. A research-grade label says the model was sampled well, not that the model is right.
- Each mechanism has been checked on its own. The combined model has been explored with ablations, but its biological predictions have not been validated, and no published figure has been fully reproduced.
- The cohesin study against Fbn2 data has not been run.
- Influence matrices are differences between simulated arms of the configured model, in reduced units. The reported runs are preliminary by the project's sampling standard: the 3D test lasts 240 time units, shorter than the relaxation time of its domains, the strand-crossing and environment-size runs last about 1,200 time units with 2 replicas, and no enhancer-to-gene scan has been run. Research-scale versions exist and have not been run.
- Filler beads (`surroundings.py`) remove the wall around a region of interest and crowd it, but they are not chromatin: they have no connectivity, so they add no entanglement and no slow polymer relaxation. The evidence that they restore distances is one preliminary case.
