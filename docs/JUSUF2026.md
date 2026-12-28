# Jusuf et al. 2026 polymer parameters at 1 kb

Preset `jusuf2026_1kb` ("Jusuf 2026 polymer · 2 Mb at 1 kb") puts the loop-extrusion model of Jusuf et al. (2026) into this engine. The comparison with this repository's 200 bp nucleosome-unit mechanics is the component study `resolution_jusuf2026`.

**Source.** J. M. Jusuf, J. H. Yang, J. Toppen, S. Grosse-Holz, M. Gabriele, P. Mach, I. M. Flyamer, C. Zechner, L. Giorgetti, L. A. Mirny, A. S. Hansen. *Genome-wide absolute quantification of chromatin looping.* Nat. Struct. Mol. Biol. (2026), [doi:10.1038/s41594-026-01819-2](https://doi.org/10.1038/s41594-026-01819-2); preprint [bioRxiv 2025.01.13.632736](https://www.biorxiv.org/content/10.1101/2025.01.13.632736v1).

Every number below was read from the authors' simulation code, [ahansenlab/AbsQuant_analysis_code](https://github.com/ahansenlab/AbsQuant_analysis_code) (MIT licence), `scripts/polysim/3D_polysim_with_loopextr_with_EP_3kBT.py` and `DSB_smcTranslocator_v2.pyx`, and their ground-truth tables in `references/hansen/source-tables/` (Zenodo 14600051, CC-BY-4.0). The physical calibration below is from the paper's Supplementary Information (section "3D polymer simulations", read on 2026-11-30 in the journal's PDF viewer), which also confirms the code's force, layout and extrusion values.

## Source model in brief

- Polychrom/OpenMM, variable-step Langevin integrator (error tolerance 0.01, collision rate 1), CUDA, mixed precision.
- 70,000 monomers at 1 kb: **35 tandem copies of one 2,000-monomer (2 Mb) unit** with the same features. The source analysis maps the unit to mm39 chr1:34.0–36.0 Mb.
- Three runs: with extrusion and E-P attraction (main), with extrusion and no attraction (background for E-P), and neither (used for their length and time calibration).

## A baseline, not the full model

The Jusuf parameters define the **polymer and loop-extrusion baseline** only. In their model, enhancer–promoter contacts come from a generic 3 kT attraction between fixed "sticky" monomers. Transcription-factor-mediated interactions and transcription activation are not modeled explicitly there.

Chromatin Studio goes beyond that baseline. Transcription factors and coactivators are explicit diffusing proteins with finite valence and reversible chromatin binding, and enhancer/promoter regions recruit them. Contact-dependent regulation, promoter switching, initiation, elongation and RNA are simulated. Marks and nucleosome occupancy can gate binding. In the preset, the `EP` mark and its pair well stand in for the source's sticky elements so that the baseline can be reproduced and compared. Since 2026-12-26 the presets carry that well at a capped depth, and the published depth is a named option (see "E-P attraction: published and capped" below). In models that include TF/coactivator recruitment, explicit bridging can replace or supplement that well. The Jusuf values are not evidence for any of those additional mechanisms. Each one needs its own parameters and checks (see [COMPONENT_STUDIES.md](COMPONENT_STUDIES.md)).

## Parameter mapping

| Quantity | Source (polychrom) | This engine | Notes |
| --- | --- | --- | --- |
| Genomic resolution | 1 kb per monomer | `bp_per_bead` 1000, `representation` coarse | |
| Chain | 70,000 monomers (35 × 2 Mb unit) | 2,000 beads (one unit) | The study's 1D check tiles three units to match the tandem copies. |
| Bond | harmonic, length 1, wiggle 0.1: U = kT (r − 1)² / 0.1² | `bond_length` 1.0, `bond_k` 200 (U = ½ k (r − b)²) | Same energy. |
| Bending | `angle_force` k = 0.05 kT (harmonic in angle) | `persistence_length` 0.05 | This engine's U = (ℓp/b)(1 − cos θ) equals the source for small angles. Effectively a flexible chain. |
| Excluded volume | `heteropolymer_SSW` repulsion 3 kT at r = 0, radius 1.05 | `repulsion` 6.0 (peak ε/2 = 3 kT), contact radius 1.0 | 5% smaller core radius: this engine sets it to the bond length. Both are soft cores that let chains cross. |
| E-P attraction | 11 sticky monomers per unit (250, 372, 540, 745, 775, 833, 961, 1202, 1330, 1640, 1722), 3 kT, radius 2 | mark `EP` (no decay or spreading) on those beads; `state_interactions` EP–EP strength 4.8, radius 2.0 | Published depth (`ep_attraction="published"`, preset `jusuf2026_1kb_published`): 4.8 makes the combined E-P pair minimum −3.0 kT at r = 0.82. Shapes differ: the source well is a flat −3 kT between 1.2 and 1.85 and zero at the core's edge (1.05), so two overlapping sticky monomers cost +3 kT there; this one is a smooth polynomial that reaches into the core, so two overlapping sticky beads sit at −1.8 kT. Presets `jusuf2026_1kb` and `coarse_1kb` use the capped depth 0.3 instead (below). |
| Confinement | sphere at volume density 0.3, linear wall with slope 1 kT per diameter | `confinement_radius` 11.675 for 2,000 beads, `confinement_stiffness` 1.0 | R = (3N / (4π · 0.3))^(1/3). The harmonic wall has the same force at one diameter of penetration and is softer below it. |
| CTCF sites | left anchors (stall left-moving legs): 200 (0.9), 330 (0.3), 724 (0.95), 1425 (0.4), 1433 (0.3), 1604 (0.4); right anchors (stall right-moving legs): 574 (0.6), 694 (0.8), 866 (0.95), 1241 (0.1), 1390 (0.6), 1580 (0.6), 1752 (0.8), 1800 (0.1) | `barriers` with `direction` left/right and the new optional `stall_probability` | Capture probabilities are the source values. One draw when a leg reaches the site; a captured leg stays until the extruder unloads (source translocator rule). |
| Extruders | two-sided, processivity 300 kb, separation 240 kb, no long-lived fraction | `cohesin.count` 8 per 2 Mb, `step_rate`/`off_rate` = 150 (each leg moves 150 kb on average) | Count and processivity are per genomic length, so they transfer exactly. |
| Extruder bond | rest 0.5, wiggle 0.2 (k = 50) | `spring_k` 20, rest = bond length 1.0 | This engine caps `spring_k` at 20 and fixes the rest length. |
| Extrusion speed and lifetime | leg moves 1 monomer per 4 × 9,441 polymer steps. Supplementary Information: 550 bp/s per motor subunit after calibration (the code comment's "125bp/s" is an older value) | `step_rate` 0.02 per reduced time (preset) | **Not yet transferred** (needs this engine's 1 kb clock; see below). 37,764 steps × 48 µs = 1.81 s per kb, i.e. 550 bp/s per leg. Unloading after 150 kb per leg gives a mean residence of 150 / 0.55 = 273 s (4.5 min) away from CTCF. |
| CTCF lifetime boost | Supplementary Information: "b = 4" fold longer cohesin lifetime when stalled at CTCF. Released code: `ctcf_boost_factors` 4, but `boundary_coordinates = []`, so the boost is never applied | not used | The text and the released script disagree. The 1D lattice here reproduces their published looping probabilities without the boost (0.004), which suggests the published numbers came from the script as released. |
| Loading | uniform, never at sites with capture probability > 0.9 | uniform on free adjacent pairs | Minor difference at two sites (724, 866). |
| Time step | variable (Langevin) | `dt` 0.004, overdamped, `diffusion` 0.08 | One sub-step per step at these forces. |
| Contact radius for maps and loops | 3 monomers (also 2 and 5 in their supplementary table) | used by the study | |

## Their physical calibration (Supplementary Information)

They ran the chain with neither extrusion nor E-P attraction, computed the MSD of the vector between two monomers 515 apart, and fitted it to the Fbn2 loop anchors in ΔRAD21 cells (Gabriele et al. 2022; Extended Data Fig. 10d):

- **Length:** matching 2⟨R²⟩ gives a monomer size of about **21 nm** (1 kb per monomer).
- **Time:** minimizing the MSD error gives an integration step of about **48 µs**. One saved block (2,360 steps) is about 0.11 s, and the whole run about 30 h of biological time.
- **Extrusion:** with the 1D parameters, about **550 bp/s per motor subunit**.

**Why their clock does not carry over directly.** Their 48 µs is per step of polychrom's variable-step Langevin integrator, with their mass and friction. This engine's reduced time unit is a different integrator unit, so the seconds have to be refitted the same way: bare `jusuf2026_1kb` polymer, 515-bead pair MSD against `fbn2-rad21-2h-fit-corrected` in `references/hansen`. That fit has two built-in checks. The fitted monomer size should come out near their 21 nm, because the chain's forces and density are the same. With the fitted clock, cohesin rates set to 550 bp/s and 273 s should then reproduce their 1D behaviour in seconds. After that, the extrusion model can be compared with Fbn2 looping (about 3–6.5% looped, 10–30 min loops; Gabriele 2022) as a prediction.

**Compared with the 200 bp model** (clock scan on the owner's PC, 12.9 nm and 13.4 µs per unit, `needs_review`; fitted to single-nucleosome MSD in HeLa, Shinkai 2016):

| Genomic separation | Jusuf 1 kb model | 200 bp model (scan baseline) |
| --- | --- | --- |
| 1 kb | 21 nm (one bond, by construction) | 41 nm |
| 5 kb | about 47 nm (ideal-chain estimate, 21 nm × √5) | 98 nm |
| 10 kb | about 66 nm (21 nm × √10) | 123 nm |

At kb scales the two calibrations differ by about 2× in spatial size. The 1 kb values above are estimates from the bond length. Measured in the bare 1 kb chain (below), ⟨R²⟩ is 7.39 at 5 kb and 16.5 at 10 kb in bond units, so at 21 nm per bead the distances are 57 nm and 85 nm.

## This engine's 1 kb clock (fitted 2026-11-30, owner's PC; not yet accepted)

**Run.** Bare `jusuf2026_1kb` polymer: no extrusion, no E-P attraction, no marks. 2,000 beads in the one-unit sphere (radius 11.675). Native OpenMM CUDA engine, dt 0.004. 4 replicas × 340,000 reduced units (85 million steps each), the first 20,000 discarded. Pair MSD of R = r[i+515] − r[i], averaged over 12 pairs from 600–1115 to 875–1390 (the pair 742–1257 is reported separately). Fit with `calibration.fit_time_mapping` to `fbn2-rad21-2h-fit-corrected`, window 20–1,200 s, as for the 10 kb baseline. Summary: [`references/hansen/clock-1kb-jusuf2026/`](../references/hansen/clock-1kb-jusuf2026/).

| Quantity | Value |
| --- | --- |
| Length (2⟨R²⟩ at 515 beads) | **47.1 nm per bead** (95%: 46.8–47.8 over replicas; 46.0–48.6 over half-trajectory blocks) |
| Time | **0.0755 s per reduced unit** (0.30 ms per step at dt 0.004; 95%: 0.072–0.079 over replicas, 0.068–0.085 over blocks) |
| Fit | log RMSE 0.058; MSD slope 0.48 (model) vs 0.54 (data); `fitted` by the acceptance thresholds |
| Window sensitivity | 0.082 (20–600 s), 0.074 (60–1,200 s), 0.072 (20–2,400 s), 0.069 (20–3,600 s) s per unit, all `fitted` |
| Holdout (no refit, 20–1,200 s) | log RMSE 0.36, model 30% below the held-out MSD; ⟨R²⟩ predicted 5% low (0.402 vs 0.423 µm²). The two Fbn2 subsets themselves differ by about 1.4–1.6× in MSD at 20–200 s. |
| dt check (dt 0.002 vs 0.004, 40,000 units) | ⟨R²(s)⟩ for s ≤ 50 and bead/pair MSD at lags 10–500 within 0.8% |

**The length check fails, and the reason is the box, not the chain.** ⟨R²(515)⟩ is 181 bond units², close to the value for two random points in the sphere (1.2 R² = 164). ⟨R²(s)⟩/s levels off at 1.73 for s = 20–50 and falls from s ≈ 100 on, as the chain meets the wall. Extrapolated as an unconfined (melt-like) chain, ⟨R²(515)⟩ = 515 × 1.73 = 892, which gives **21.2 nm per bead, against the source's 21 nm**. So the local chain reproduces their model. But one 2 Mb unit in its own density-0.3 sphere is much smaller than their 35 copies (radius 38.2), and at 515 kb it is confinement-limited. The clock above is therefore the clock of this preset as it stands, not a reproduction of theirs. Using 21 nm with this preset is not possible either: its MSD plateau (2 × 181 × 0.021² ≈ 0.15 µm²) is below the measured Fbn2 MSD from about 260 s on. A fit in their own geometry (one 70,000-bead chain in the source sphere, no periodic images) is being prepared separately.

**Cross-check with the 200 bp clock.** With 47.1 nm and 0.0755 s, the single-bead MSD at 0.05–0.5 s (3D, no camera model) is about 0.0043 t^0.74 µm². That is 0.09–0.19 times the HeLa nucleosome curve, 0.018 t^0.44 µm² (Shinkai 2016), which the 200 bp clock was fitted to. Under this box-limited clock the 1 kb bead is far slower at sub-second times than a nucleosome, and its exponent is still in the bead's local crossover. The two clocks do not agree. The source-geometry fit is the like-for-like test.

**Extrusion in seconds (not yet run).** At 0.0755 s per unit, the source's 550 bp/s per motor subunit is 0.55 beads/s = 0.042 leg steps per reduced unit, and their 273 s residence is 3,600 reduced units. These would convert the preset's reduced rates once a clock is accepted.

## What the comparison study does

`python -m chromatin_studio.components run resolution_jusuf2026 --scale standard --jobs 4 --output <outside the repo>`

1. **Lattice (1D only).** Extrusion on three tandem units at 1 kb and at 200 bp, scored with the source's own loop rule (both anchors held by legs connected through legs within 1 kb). Compared with the source's simulated CTCF looping probabilities. Seconds to minutes.
2. **Polymer (3D)** on the 200 kb window 700–900 kb of the unit (CTCF loop 724–866, E-P elements 745, 775, 833), at 1 kb with the source forces and at 200 bp with the repository's nucleosome-unit mechanics (bond 0.85, `bond_k` 45, `persistence_length` 2.0, `repulsion` 8), each with and without the E-P attraction. Features land on the central 200 bp sub-bead; capture probabilities, extruder density and processivity per kb are unchanged. Lengths are matched between models at 10 kb (mean-square distance), so the 200 bp contact radius is the 1 kb radius divided by that scale factor. Extrusion runs at one leg step per bead diffusion time b²/D in each model. Reports P(s) slope (10–100 kb), E-P contact gain, CTCF anchor contact and CPU cost per extruder lifetime.

The cross-resolution checks measure consistency between two models. Neither is fitted to Micro-C or imaging here, and the source values are simulation outputs, not measurements.

## Results so far

- **Lattice, three tandem units, 600 extruder lifetimes:** mean absolute difference from the source's 13 CTCF looping probabilities 0.004 at 1 kb (for example 724–866: 0.164 against 0.185; 1604–1752: 0.066 against 0.074), and 0.004 between 200 bp and 1 kb. The extrusion rules and the layout transfer reproduce the source model. With a single unit (free ends) the difference rises to 0.012, mostly at sites near the unit ends.
- **Polymer, standard scale (Home_PC CPU, frozen source 71c042e, 3 replicas × 4 extruder lifetimes, finished 2026-11-30 23:37 UTC):** 2 of 3 checks pass (the two lattice checks above, 0.0034 and 0.0037). The P(s) slope check fails: over 10–100 kb, 1 kb gives −0.68 and 200 bp −0.10. This is a confinement artifact of the study design, not a resolution effect. Each model's sphere held the window at density 0.3 in its own bond units. After matching lengths at 10 kb (λ = 0.505), the 200 bp sphere had radius 3.98 against 5.42, about 2.5 times less volume. Its chain filled the sphere by about 15–20 kb, so ⟨R²(s)⟩ sat at the uniform-sphere value and P(s) stopped falling. Every contact cutoff, including one matched so that P(10 kb) is equal, gives the same difference of about 0.58. The 1 kb window is also wall-limited beyond about 50 kb. The E-P contact gains (1 kb +0.003, 200 bp −0.006; source model 0.077) and the 1 kb CTCF 724–866 drop with attraction on (0.29 against 0.56) are all within 1–2 standard errors. With about 9 independent samples per case (3 replicas × 3 post-burn-in lifetimes), these runs cannot resolve them. CPU per extruder lifetime: 1 kb 0.22 h, 200 bp 1.18 h (5.3 times).
- **Scale `matched_volume` (added 2026-12-01, not yet run):** this rerun fixes the design. The 200 bp sphere gets the 1 kb sphere's physical volume (radius divided by `length_ratio_200bp` = 0.32, from ⟨R²(2 kb)⟩ of the standard run). Lengths are matched at 2 kb, the slope is fitted over 5–30 kb, and the runs are 16 lifetimes long. The analysis reports the matched λ beside the input ratio, so the choice can be checked.

The general lesson for main simulations: a short window in its own wall distorts structure beyond about 50 kb at either scale. Model the whole region of interest in one sphere instead.

## E-P attraction: published and capped

Added 2026-12-26. Tool and method: [tools/calibration/ep-stickiness](../tools/calibration/ep-stickiness/README.md); numbers and figure: paper Section 2.

- **The pair energy is not the source's.** `heteropolymer_SSW` (polychrom, read from the library's source) is a bounded core of 3 kT inside 1.05 and a smooth square well of 3 kT between 1.05 and 2. This engine has one well shape, which starts at r = 0. The mapping of 2026-11-30 matched the depth of the pair minimum (−3 kT) and nothing else.
- **Many beads.** Every sticky bead that joins a group gains about 3 kT per bead already there. The lowest-energy arrangement of all 11 is one cluster in both models: about −127 kT at a radius of gyration of 1.0 with the source's pair energy (numerical minimisation; the true minimum can only be lower), and −153 kT at 0.5 with this engine's. The engine's version packs them into the volume of one bead. This is a calculation of energies, not a statement about the published simulations.
- **In runs (preliminary).** Started together, all 11 stay together; from a normal start no group of four formed in the time simulated. A hub is therefore a one-way state that a long run can fall into.
- **Capped well.** `ep_attraction="capped"`: 0.8 of the depth the soft core can balance at radius 2, which is 0.3 kT (pair minimum −0.17 kT). It is bounded for any number of beads and it is close to no stickiness at all.
- **Which is used.** `schema.JUSUF2026_EP_DEFAULT = "capped"` for the presets `jusuf2026_1kb` and `coarse_1kb`. `jusuf2026_config(...)` itself still defaults to the published well, so studies that call it are unchanged. Results recorded on the two presets before 2026-12-26 used the published well.
- **What neither gives.** A 3 kT enhancer–promoter bond without the trap needs a pair energy this engine does not have (the source's shell-shaped well outside a harder core) or binding with a limited number of partners, which is what the explicit proteins of `coarse_1kb` provide.

## Limits of this transcription

- The preset is the source model's mechanics in this engine's integrator. It is not their simulation: overdamped Euler–Maruyama instead of variable-step Langevin, a single 2 Mb unit instead of 35 copies, a harmonic instead of linear wall, a smooth instead of flat-bottomed attraction well, and a softer extruder bond.
- This engine's 1 kb clock (47.1 nm, 0.0755 s per unit, above) is fitted to the same Fbn2 data but box-limited, and not yet accepted. Their calibration (21 nm, 48 µs per polychrom step, 550 bp/s) applies to their integrator.
- Implied cohesin residence away from CTCF is 4.5 min, shorter than the ~22 min measured for cohesin overall (Hansen et al. 2017). Their paper describes a 4× longer residence at CTCF, but the released code does not apply it.
