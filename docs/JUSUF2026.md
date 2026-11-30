# Jusuf et al. 2026 polymer parameters at 1 kb

Preset `jusuf2026_1kb` ("Jusuf 2026 polymer · 2 Mb at 1 kb") puts the loop-extrusion model of Jusuf et al. (2026) into this engine. The comparison with this repository's 200 bp nucleosome-unit mechanics is the component study `resolution_jusuf2026`.

**Source.** J. M. Jusuf, J. H. Yang, J. Toppen, S. Grosse-Holz, M. Gabriele, P. Mach, I. M. Flyamer, C. Zechner, L. Giorgetti, L. A. Mirny, A. S. Hansen. *Genome-wide absolute quantification of chromatin looping.* Nat. Struct. Mol. Biol. (2026), [doi:10.1038/s41594-026-01819-2](https://doi.org/10.1038/s41594-026-01819-2); preprint [bioRxiv 2025.01.13.632736](https://www.biorxiv.org/content/10.1101/2025.01.13.632736v1).

Every number below was read from the authors' simulation code, [ahansenlab/AbsQuant_analysis_code](https://github.com/ahansenlab/AbsQuant_analysis_code) (MIT licence), `scripts/polysim/3D_polysim_with_loopextr_with_EP_3kBT.py` and `DSB_smcTranslocator_v2.pyx`, and their ground-truth tables in `references/hansen/source-tables/` (Zenodo 14600051, CC-BY-4.0). The paper's Supplementary Methods PDF, which states the physical length and time calibration, was not read for this transcription (it could not be fetched from this environment). So no nanometre or second value from it is used here.

## Source model in brief

- Polychrom/OpenMM, variable-step Langevin integrator (error tolerance 0.01, collision rate 1), CUDA, mixed precision.
- 70,000 monomers at 1 kb: **35 tandem copies of one 2,000-monomer (2 Mb) unit** with the same features. The source analysis maps the unit to mm39 chr1:34.0–36.0 Mb.
- Three runs: with extrusion and E-P attraction (main), with extrusion and no attraction (background for E-P), and neither (used for their length and time calibration).

## A baseline, not the full model

The Jusuf parameters define the **polymer and loop-extrusion baseline** only. In their model, enhancer–promoter contacts come from a generic 3 kT attraction between fixed "sticky" monomers. Transcription-factor-mediated interactions and transcription activation are not modeled explicitly there.

Chromatin Studio goes beyond that baseline. Transcription factors and coactivators are explicit diffusing proteins with finite valence and reversible chromatin binding, and enhancer/promoter regions recruit them. Contact-dependent regulation, promoter switching, initiation, elongation and RNA are simulated. Marks and nucleosome occupancy can gate binding. In the preset, the `EP` mark and its pair well stand in for the source's sticky elements so that the baseline can be reproduced and compared. In models that include TF/coactivator recruitment, explicit bridging can replace or supplement that well. The Jusuf values are not evidence for any of those additional mechanisms. Each one needs its own parameters and checks (see [COMPONENT_STUDIES.md](COMPONENT_STUDIES.md)).

## Parameter mapping

| Quantity | Source (polychrom) | This engine | Notes |
| --- | --- | --- | --- |
| Genomic resolution | 1 kb per monomer | `bp_per_bead` 1000, `representation` coarse | |
| Chain | 70,000 monomers (35 × 2 Mb unit) | 2,000 beads (one unit) | The study's 1D check tiles three units to match the tandem copies. |
| Bond | harmonic, length 1, wiggle 0.1: U = kT (r − 1)² / 0.1² | `bond_length` 1.0, `bond_k` 200 (U = ½ k (r − b)²) | Same energy. |
| Bending | `angle_force` k = 0.05 kT (harmonic in angle) | `persistence_length` 0.05 | This engine's U = (ℓp/b)(1 − cos θ) equals the source for small angles. Effectively a flexible chain. |
| Excluded volume | `heteropolymer_SSW` repulsion 3 kT at r = 0, radius 1.05 | `repulsion` 6.0 (peak ε/2 = 3 kT), contact radius 1.0 | 5% smaller core radius: this engine sets it to the bond length. Both are soft cores that let chains cross. |
| E-P attraction | 11 sticky monomers per unit (250, 372, 540, 745, 775, 833, 961, 1202, 1330, 1640, 1722), 3 kT, radius 2 | mark `EP` (no decay or spreading) on those beads; `state_interactions` EP–EP strength 4.8, radius 2.0 | 4.8 makes the combined E-P pair minimum −3.0 kT (at r = 0.82, source at about 1.05). Shapes differ: the source well is flat to the core; this one is a smooth polynomial. |
| Confinement | sphere at volume density 0.3, linear wall with slope 1 kT per diameter | `confinement_radius` 11.675 for 2,000 beads, `confinement_stiffness` 1.0 | R = (3N / (4π · 0.3))^(1/3). The harmonic wall has the same force at one diameter of penetration and is softer below it. |
| CTCF sites | left anchors (stall left-moving legs): 200 (0.9), 330 (0.3), 724 (0.95), 1425 (0.4), 1433 (0.3), 1604 (0.4); right anchors (stall right-moving legs): 574 (0.6), 694 (0.8), 866 (0.95), 1241 (0.1), 1390 (0.6), 1580 (0.6), 1752 (0.8), 1800 (0.1) | `barriers` with `direction` left/right and the new optional `stall_probability` | Capture probabilities are the source values. One draw when a leg reaches the site; a captured leg stays until the extruder unloads (source translocator rule). |
| Extruders | two-sided, processivity 300 kb, separation 240 kb, no long-lived fraction | `cohesin.count` 8 per 2 Mb, `step_rate`/`off_rate` = 150 (each leg moves 150 kb on average) | Count and processivity are per genomic length, so they transfer exactly. |
| Extruder bond | rest 0.5, wiggle 0.2 (k = 50) | `spring_k` 20, rest = bond length 1.0 | This engine caps `spring_k` at 20 and fixes the rest length. |
| Extrusion speed and lifetime | leg moves 1 monomer per 4 × 9,441 polymer steps; code comment: "resulting in 125bp/s extruding speed (one motor)" | `step_rate` 0.02 per reduced time (preset) | **Not transferred.** The source time unit is a count of variable-length integrator steps, and the comment's seconds come from their calibration. If 125 bp/s is per leg, the implied lifetime is 150 kb / 0.125 kb/s = 20 min, consistent with the ~20 min CTCF-loop lifetime the paper cites. This engine has no fitted 1 kb clock, so the preset picks a reduced speed (one leg step per 50 time units, about 4 bead diffusion times) and keeps processivity exact. |
| CTCF lifetime boost | `ctcf_boost_factors` 4, but `boundary_coordinates = []` | not used | Inactive in the source run, so nothing to transfer. |
| Loading | uniform, never at sites with capture probability > 0.9 | uniform on free adjacent pairs | Minor difference at two sites (724, 866). |
| Time step | variable (Langevin) | `dt` 0.004, overdamped, `diffusion` 0.08 | One sub-step per step at these forces. |
| Contact radius for maps and loops | 3 monomers (also 2 and 5 in their supplementary table) | used by the study | |

## What the comparison study does

`python -m chromatin_studio.components run resolution_jusuf2026 --scale standard --jobs 4 --output <outside the repo>`

1. **Lattice (1D only).** Extrusion on three tandem units at 1 kb and at 200 bp, scored with the source's own loop rule (both anchors held by legs connected through legs within 1 kb). Compared with the source's simulated CTCF looping probabilities. Seconds to minutes.
2. **Polymer (3D)** on the 200 kb window 700–900 kb of the unit (CTCF loop 724–866, E-P elements 745, 775, 833), at 1 kb with the source forces and at 200 bp with the repository's nucleosome-unit mechanics (bond 0.85, `bond_k` 45, `persistence_length` 2.0, `repulsion` 8), each with and without the E-P attraction. Features land on the central 200 bp sub-bead; capture probabilities, extruder density and processivity per kb are unchanged. Lengths are matched between models at 10 kb (mean-square distance), so the 200 bp contact radius is the 1 kb radius divided by that scale factor. Extrusion runs at one leg step per bead diffusion time b²/D in each model. Reports P(s) slope (10–100 kb), E-P contact gain, CTCF anchor contact and CPU cost per extruder lifetime.

The cross-resolution checks measure consistency between two models. Neither is fitted to Micro-C or imaging here, and the source values are simulation outputs, not measurements.

## Results so far (2026-11-30, cloud CPU, this checkout)

- **Lattice, three tandem units, 600 extruder lifetimes:** mean absolute difference from the source's 13 CTCF looping probabilities 0.004 at 1 kb (for example 724–866: 0.164 against 0.185; 1604–1752: 0.066 against 0.074), and 0.004 between 200 bp and 1 kb. The extrusion rules and the layout transfer reproduce the source model. With a single unit (free ends) the difference rises to 0.012, mostly at sites near the unit ends.
- **Polymer:** smoke scale only so far (not evidence). It measured the cost: on this window the 200 bp model needs about 6.6 times the CPU time of the 1 kb model per extruder lifetime (1,000 against 200 beads, and a shorter time step). The standard 3D run is in progress; see [PROJECT_STATUS.md](PROJECT_STATUS.md).

## Limits of this transcription

- The preset is the source model's mechanics in this engine's integrator. It is not their simulation: overdamped Euler–Maruyama instead of variable-step Langevin, a single 2 Mb unit instead of 35 copies, a harmonic instead of linear wall, a smooth instead of flat-bottomed attraction well, and a softer extruder bond.
- No physical clock. Times stay reduced; the 1 kb clock still has to be fitted (as for 200 bp in the clock scan), for example to the Fbn2 RAD21-depleted MSD as the source did.
- Their calibrated nm and seconds per unit (Supplementary Methods, Extended Data Fig. 10d) are not used and not reproduced here.
