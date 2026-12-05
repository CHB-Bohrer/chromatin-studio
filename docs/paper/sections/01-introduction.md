<!--
Section: Introduction and design
Update when: the scope, the architecture, the set of mechanisms, or the size limits change.
Code: chromatin_studio/engine.py (Simulation), schema.py (limits), server.py, static/app.js.
Sources: docs/PROJECT_STATUS.md "Intended scientific scope", docs/DEVELOPMENT.md "Architecture map".
-->

# Introduction: what the software is for

## The question

Genes are switched on and off by molecules that have to find them. A transcription factor diffuses through the nucleus, bumps into chromatin, sticks for a while, and leaves. Whether it sticks depends on the DNA, on whether a nucleosome is in the way, and on chemical marks on the histones. Enzymes it brings along can change those marks. Far-away enhancers can loop over to a promoter, helped or blocked by cohesin and by where the locus sits in the nucleus. The result, in the end, is a gene that fires in bursts.

Each of these steps has been studied on its own. What is hard is to see how they act **together**, because they happen on different scales of space and time and feed back on each other. Chromatin Studio is built to put them in one simulation where every step is explicit, every step can be turned off, and every number can be traced back to its source.

## The design in one picture

![**How the pieces connect.** Each box is a mechanism with its own section. Arrows show which quantity affects which. Most arrows can be switched off individually, which is how ablation studies work.](figures/fig-feedback.svg){#fig:feedback width=100%}

The simulation has two kinds of state:

1. **Positions** of beads in 3D: the chromatin chain, the protein molecules, and released RNA. These move by Brownian motion under forces (Section 2).
2. **Discrete states** on the genome and on molecules: which protein is bonded to which nucleosome site, which histone marks each nucleosome carries, whether each nucleosome site is occupied, where cohesin legs are, whether a promoter is ON, where each polymerase is. These change by random events with set rates (Sections 3 to 7).

In the 1 kb model the two kinds of state live at different resolutions. Positions belong to **beads** (1 kb each). The genomic states belong to **nucleosome sites**, five per bead, on a finer one-dimensional lattice underneath (see the figure in the next section, and Section 4). A transcription factor therefore binds a particular nucleosome or linker site, not a whole kilobase, and its binding and release depend on that site's own state.

Each time step first moves the particles, then updates all the discrete states using the new positions. Section 8 explains why this split is reasonable and where it can fail.

## Reduced units

All inputs are in **reduced units**. Energy is measured in units of thermal energy ($k_BT = 1$). Length is measured in units of the chromatin bond length (one bead spacing, 1 kb along the DNA). Time is whatever unit makes the diffusion coefficients come out as entered. Converting to nanometres and seconds needs a calibration against data (Section 11). A first clock for the 1 kb model exists but is not yet accepted, so for now compare runs with each other, not with seconds on a stopwatch.

## One scale: 1 kb per bead

The project works at **1 kb per bead**, the scale of the Hansen and Mirny groups' polymer model (Jusuf et al. 2026). The default model, **1 kb working model · 2 Mb** (`coarse_1kb`), is one 2 Mb unit of that model: their bond, bending and soft-core forces, 14 CTCF sites with capture probabilities, 11 enhancer/promoter elements and two-sided cohesin (Section 5; mapping in `docs/JUSUF2026.md`). On top of that baseline it adds what the source does not have: five nucleosome sites inside every bead, an explicit transcription factor and coactivator, an HP1-like reader on an H3K9me3 domain, and one transcribed gene. Its protein, mark and gene rates are illustrative placeholders until each is calibrated. The bare baseline is kept as the preset **Jusuf 2026 polymer · 2 Mb at 1 kb** (`jusuf2026_1kb`).

Finer (200 bp, one nucleosome per bead) and coarser (10 kb) models are still in the code, listed in the interface as **calibration references**. They are not used for new work. The 200 bp model has one job: to serve as the detailed reference against which the rules inside 1 kb beads are calibrated (Section 11). Earlier results obtained with them stay attributable to them.

![**A 1 kb bead and its interior.** The bead is one particle in the 3D polymer, joined to its neighbours by springs. Inside it, five nucleosome sites (about 200 bp each) sit on a one-dimensional lattice; each site is occupied or vacant, carries its own marks, and can hold bound factors. Forces act on the bead; reactions act on the sites. The rules that connect the two levels are listed on the right and explained in Section 4. Cartoon, not to scale.](figures/fig-bead-interior.svg){#fig:interior width=100%}

## Has this approach been used before?

Coarse polymer beads that carry a chromatin state are common; beads that keep an explicit list of their nucleosomes are not. The closest published work falls into four groups.

- **One state per coarse bead.** Many 3D models give each bead a single epigenetic state or colour: 10 kb monomers with a Drosophila chromatin state (Jost et al. 2014, *Nucleic Acids Res.*, doi:10.1093/nar/gku698); 3 kb beads, about 15 nucleosomes, that switch between active and inactive marks as the polymer folds (Michieletto, Orlandini & Marenduzzo 2016, *Phys. Rev. X* 6, 041047); and 1–3 kb beads coloured from ChromHMM states that decide which diffusing factors bind them (Brackley et al. 2016, *Nucleic Acids Res.*, doi:10.1093/nar/gkw135). The strings-and-binders models give polymer sites binding types for diffusing binders (Barbieri et al. 2012, *PNAS*, doi:10.1073/pnas.1204799109).
- **1 kb beads with state-dependent mechanics and factor binding.** The HiP-HoP model (Buckle et al. 2018, *Mol. Cell*, doi:10.1016/j.molcel.2018.09.016) uses 1 kb beads, makes H3K27ac-marked regions less compact, and lets factors bind beads chosen from ATAC-seq peaks. It is the nearest published relative of this model's 1 kb level.
- **Mapping a fine model onto coarse beads.** Ghosh & Jost (2018, *PLoS Comput. Biol.*, doi:10.1371/journal.pcbi.1006159) derive coarse models in which each monomer stands for several fine monomers, adjusting stiffness and density so the coarse chain reproduces the fine one. They keep one epigenomic state per 10 kb monomer and fit the interaction energy at the coarse scale rather than deriving it from the fine model.
- **Nucleosome-resolution models with marks and readers.** Here every bead is one nucleosome carrying its own marks and bound readers: H3K9me3 and HP1 on each histone tail across a whole chromosome (MacPherson, Beltran & Spakowitz 2018, *PNAS*, doi:10.1073/pnas.1812268115; Sandholtz, MacPherson & Spakowitz 2020, *PNAS*, doi:10.1073/pnas.1920499117; Wakim, Sandholtz & Spakowitz 2021, *Biophys. J.* 120, 4932) and mark switching coupled to dynamics (Katava, Shi & Thirumalai 2022, *Biophys. J.*, doi:10.1016/j.bpj.2022.07.001). Bottom-up multiscale chromatin models such as 1CPN (Lequieu et al. 2019, *J. Chem. Phys.*, doi:10.1063/1.5092976) build up from nucleosome structure.

What this project combines, and what the search above did not find in one model, is a 1 kb 3D polymer whose beads each hold an explicit set of nucleosome sites with their own occupancy, marks and bound factors, with binding and release decided per site. That is a statement about the papers found, not a claim of priority **[Assumption: a literature search on 2026-12-05, not a systematic review]**. Two lessons from this work carry over. A coarse model needs its interaction strengths re-derived when the bead size changes (Ghosh & Jost), and nucleosome-level models are the natural reference for that derivation, which is how the 200 bp model is used here (Section 11).

Model size is no longer capped. Above the sizes below, validation only warns that the CPU engine and the live view will be slow:

| Quantity | Warning above |
|---|---|
| Chromatin beads | 4,000 |
| Chromatin plus protein particles | 6,000 |
| Cohesin complexes | 256 |

Hard limits remain for individually tracked RNA (5,000), genes (256) and regulatory or tethering elements (128 each); up to 1,024 protein species and 256 marks are accepted. Measured cost per step of the default 2 Mb model (2,000 beads, 10,000 nucleosome sites, 72 proteins) on one CPU core is about 28 ms (Section 8). A 20 Mb region at 1 kb needs 20,000 beads; that is practical for the bare polymer on the GPU engine, while the full chemistry still runs on the host CPU (Section 8).

## How the code is organised

The program is a small Python package with a local web server and a browser interface. The interface is written in plain JavaScript, HTML and CSS, without a web framework such as React or Vue, so it runs from the repository with no build step.

| Part | What it does |
|---|---|
| `schema.py` | Defines every setting, its default and allowed range, and rejects invalid models. |
| `engine.py` | Holds the state, computes forces, moves particles, runs all reactions, and writes read-only snapshots. |
| `transcription.py` | Promoter switching, polymerases and individual RNA. |
| `nucleus.py` | The ellipsoidal nuclear envelope. |
| `components/` | Single-mechanism studies with checks against references (Section 10). |
| `calibration.py`, `kinetics.py` | Tools to map reduced units to physical ones. |
| `openmm_backend.py`, `openmm_native.py` | Optional OpenMM integrators. |
| `server.py`, `static/` | The local web app. |
| `cluster.py`, `batch.py` | Export of a model as a job for a computing cluster. |

Three rules hold across the code. First, anything that only **reads** the state (snapshots, charts, rate tables) never draws a random number or changes the physics, so watching a run never alters it. Second, new mechanisms are **optional** and off by default, and a model that does not use them gives the exact same trajectory for the same seed as before. Third, the program never silently substitutes something: if you ask for a GPU backend that is not available, it stops with an error.
