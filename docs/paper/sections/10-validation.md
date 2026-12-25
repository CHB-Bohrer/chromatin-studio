<!--
Section: Validation against theory and experiments
Update when: any component study, extra check or experimental comparison is added or rerun.
Code: chromatin_studio/components/*.py, chromatin_studio/influence.py, chromatin_studio/topology.py, chromatin_studio/surroundings.py, chromatin_studio/sampling.py, chromatin_studio/benchmarks.py, docs/paper/analysis/extra_checks.py, docs/paper/analysis/research_grade.py.
Data: docs/paper/data/*.json (collected by docs/paper/analysis/collect.py).
Sources: docs/COMPONENT_STUDIES.md, docs/PROJECT_STATUS.md "Experiment-matched component studies".
-->

# Validation: does each part work?

::: {.box}
**Short version.** Every mechanism has been run on its own and compared with a closed-form answer; all of those checks pass (figures in Sections 2 to 7). Against experiments, the nucleosome study shows that pioneer-like factors need slower release from nucleosomes, and the HP1α study reproduces the effect of mark density but not of competition. Under the research-grade standard adopted on 2026-12-25, 7 of the 30 simulation results in this document are research grade: the closed-form checks of kinetics and diffusion. The other 23, including every comparison with an experiment and every 3D result of the 1 kb model, are **preliminary** and marked so where they appear.
:::

## Three kinds of evidence

Every check carries one of three labels, and they are never mixed:

| Label | Question it answers | What a pass shows |
|---|---|---|
| Numerical | Does the engine follow its own stated rule? | The code does what it says. |
| Analytical | Does it match a textbook closed-form result? | The mechanism is computed correctly. |
| Experimental | Does an output fall inside a published measurement? | Agreement **under the stated unit mapping**. Not a calibration. |

Experimental checks are further tagged. **Input-matched** means the measurement was used to set the rate, so the check only confirms units. **Tuned** means one parameter was scanned to hit the measurement. Only a **prediction** actually tests the model.

## A second label: research grade or preliminary

The evidence label says what a check is compared with. It does not say whether the run behind it was long enough. A chain keeps a memory of how it was started, and that memory fades on a relaxation time that grows with about the square of the genomic separation. A run shorter than that returns its starting state with noise on top, however many frames it writes, and frames taken close together are not independent samples. Since 2026-12-25 every simulation result therefore carries a second label, set by one rule for the whole project (`docs/RESEARCH_GRADE.md`; code in `chromatin_studio/sampling.py`):

| Label | What it takes |
|---|---|
| **Research grade** | The relaxation time τ of the largest scale the conclusion uses was **measured**. At least 5 τ were discarded and 10 τ sampled in each of at least 8 independent replicas (16 for a number that something else is fitted to). Two different kinds of starting state agree, and the second half of the run agrees with the first. Halving the time step, and doubling the chain or its surroundings, changes nothing beyond 2 standard errors. The run's own error bar is at most half of what its check allows. The code was frozen and merged. |
| **Preliminary** | At least one of these is missing. The number is shown with this word next to it. It is not a conclusion, and nothing is fitted to it. |

A check against an exact formula that passes with a small error bar needs no separate time-step or size run, because the formula is the limit those runs would approach. The thresholds follow published practice for molecular and polymer simulations (Auhl et al. 2003; Chodera 2016; Grossfield et al. 2018; Knapp et al. 2018; Gapsys and de Groot 2020); the list is in `docs/RESEARCH_GRADE.md`. The label says how well the model was sampled. It does not say the model is right.

@@PAPER_MEASURED@@

**Where every result stands.** The table is generated from the recorded facts of each run (`data/research-grade-audit.json`), so a label changes only when a rerun changes the facts.

@include data/research-grade-table.md

**Reading the table.** The 7 research-grade results are closed-form checks of constant-rate kinetics and diffusion, where the relaxation time is known exactly and the runs cover many of them. The 23 preliminary results fall into four groups. Three checks (ideal chain, worm-like chain, tethers) passed only because their error bar was as wide as the allowed deviation. Six results rest on 1 to 4 replicas with nothing else checked, among them all three comparisons with experiments below. Seven come from the 1 kb studies of 2026-12-25: six are shorter than the chain's own relaxation time, which is every 3D result of that day, and the 1D CTCF scan is long enough but lacks a halved reaction interval and a run from merged code. Seven are long calibration runs, the clocks among them, whose relaxation time was never measured, so their length cannot be judged. None of the 23 is known to be wrong; the runs cannot yet show that they are right. The reruns that would settle each one, with their cost in computer time, are listed in `docs/RESEARCH_GRADE.md`.

## Summary of mechanism checks

@include data/checks-table.md

The analytical checks were rerun for this document on the current code (NumPy engine, Linux, 4 processes), except where the table says otherwise. Standard-scale runs from 2026-11-15 on the project's Windows machine gave the same outcomes (`docs/PROJECT_STATUS.md`).

## Experiment 1: nucleosomes and transcription-factor kinetics (Donovan et al.)

**[Preliminary]** 3 replicas per case, and the relaxation time, the time step and the size of the confinement were not checked. The 100-fold miss of blocking alone is far larger than the 2% scatter between replicas. Whether the slower-release rule lands inside the measured ranges is the part that needs the research-grade rerun.

**The question.** Single-molecule experiments measured how much a nucleosome slows a factor's binding and its release, for four yeast factors. Separately, titrations measured the overall affinity for nucleosomal versus naked DNA. If the two kinds of measurement are consistent, plugging the kinetic changes into a 3D search with rebinding should reproduce the affinity ratios.

**The model.** A short chain whose binding-site beads either have a static nucleosome or not, and one factor that binds only the site beads (one per bead). The measured binding slow-down is an input. The release rule is run two ways: release unchanged (the nucleosome only **blocks** access), or release slowed by the measured factor.

![**Nucleosome/DNA affinity ratio, simulated against measured.** Values above 1 mean the nucleosome weakens binding. Grey bars: measured ranges from titrations; a model value passes if it lies within a factor of 2 of that range, which is why the Reb1 square (0.37) passes. Blocking access alone (circles) overshoots by about 100-fold for Reb1 and Cbf1. Adding the measured slower release (squares) brings both into range. Pho4 and Gal4 pass with blocking alone. Values from `docs/PROJECT_STATUS.md` (24 runs, 2026-11-22).](figures/exp-donovan.svg){#fig:donovan width=82%}

**Scale and species.** These runs used one nucleosome per bead and four yeast factors. In the 1 kb model the same rules apply per nucleosome site inside a bead, so the study can be repeated there; doing so, and adding human factors, is planned (Section 13). Matched single-molecule kinetics on nucleosomal and naked DNA are much scarcer for human factors than for these yeast ones, so the choice of data set comes first.

**What it means.** Steric blocking alone cannot explain why pioneer-like factors bind nucleosomes and naked DNA about equally well; the nucleosome must also slow their release, as the experiments report. Because both kinetic ratios were inputs, this shows the kinetic and titration measurements are mutually consistent once rebinding is included. It does not explain *why* release is slower.

## Experiment 2: HP1α and H3K9me3 density (Kilic et al. 2015)

**[Preliminary]** 3 replicas per case. The tuned point misses its window by 0.01 with a standard error of 0.11, so that check cannot decide either way, and the model's error bars were not recorded for the figure.

**The question.** HP1α stays longer on nucleosome arrays with more H3K9me3, which the authors attribute to fast rebinding at neighbouring marked nucleosomes. Can rebinding alone reproduce this, and the effect of adding unlabelled competitor HP1α?

**The model.** A 12-bead array (one bead per nucleosome, the 200 bp reference scale) with 0 to 100% of beads marked, and one tagged reader. In the 1 kb model a 12-nucleosome array is about two and a half beads, and the reader binds and rebinds among the nucleosome sites inside them; that version has not been run yet. Release from marked and unmarked beads is set from the measured residences. One association hazard is tuned to the 100%-array residence ratio; everything else is a prediction.

![**HP1α residence on arrays, relative to a single marked nucleosome.** Left: against H3K9me3 density. Right: against competitor occupancy. Diamonds with bars: Kilic et al. 2015. Circles: model predictions as recorded in the project status. **[Unverified]** The status text does not say clearly whether these predictions are at the tuned hazard 1.0 or an interpolated hazard near 0.8; the 100% point (2.21) is at hazard 1.0. The model follows the density trend up to 50% but overshoots slightly at 75–100%. With competitor the model can only fall to the no-rebinding level (dashed line, ratio 1), while the measurements fall below it. Model values from `docs/PROJECT_STATUS.md` (108 runs, 2026-11-22); model error bars were not recorded there and are omitted.](figures/exp-kilic.svg){#fig:kilic width=100%}

**What it means.** 8 of 14 checks pass. Rebinding plus mark-dependent release explains the density effect. It cannot explain competition: in the model a competitor only removes sites to rebind to, which at most brings residence down to the single-nucleosome level. The measured residence goes lower. That points to a mechanism the model lacks, such as competitor-facilitated dissociation or HP1α–HP1α interactions. Interpolating the hazard scan suggests a hazard near 0.8 would fit the tuned point better; this has not yet been run.

## Experiment 3: Sox2 search on bare chromatin

**[Preliminary]** 2 replicas per case; relaxation time, time step and size not checked.

The `tf_binding` study takes the measured Sox2 bound residence times as inputs and scans the association hazard. 13 of 15 checks pass. The free interval between bindings scales as one over the hazard (9.9, 4.9 and 2.5 time units for hazards 0.08, 0.165 and 0.33). The measured 3.5 s lies between scan points, so the chosen point fails the interval and the trial count while its bound fraction (0.27 against 0.235 ± 0.047) passes. Interpolation suggests a hazard near 0.235 would meet all three. Lower diffusion barely changes the averages but makes rebinding cluster in time.

## Experiment 4: cohesin and the Fbn2 locus

The `fbn2_cohesin` study compares anchor separation with and without cohesin and CTCF against the Fbn2 live-cell data. It has not been run yet.

## Reference model: Jusuf et al. 2026 at 1 kb and at 200 bp

**[Preliminary]** (3D part) 3 replicas of 4 cohesin lifetimes, of which 1 is discarded: about 9 independent samples per case.

The `resolution_jusuf2026` study takes a published simulation as its reference, not a measurement. Its 1D part reproduces the source model's CTCF looping probabilities to 0.004 on average, at 1 kb and with the layout moved to 200 bp beads (Section 5). Its 3D part compares the source forces at 1 kb with this repository's 200 bp nucleosome-unit mechanics on one 200 kb window: contact-probability slope, the contact gain from the 3 kT enhancer–promoter attraction, and CPU cost. The standard 3D run (3 replicas × 4 cohesin lifetimes) puts the 200 bp model at 5.3 times the CPU per cohesin lifetime. Its contact-slope check fails (10–100 kb: −0.68 at 1 kb, −0.10 at 200 bp), and the failure is a design artifact, not a resolution effect. Each model's sphere was sized from bead packing in its own units, so after length matching the 200 bp chain had about 2.5 times less volume and filled it by 15–20 kb. The enhancer–promoter gains are within sampling error. A rerun with equal physical volume (scale `matched_volume`) is defined but not yet run. The general lesson is that a window in its own wall distorts structure beyond about 50 kb at either bead size.

## Influence between regions: the paired-run readout

**Status: preliminary.** The numbers in this subsection come from short runs on a cloud CPU (2026-12-25, NumPy engine). Graded against the project's sampling standard (`chromatin_studio/sampling.py`: a measured relaxation time, a burn-in of 5 and a production of 10 relaxation times, 8 independent replicas, and checks at half the time step and in a doubled system), the CTCF scan misses two criteria: its burn-in is 4.3 cohesin residence times, and it has no run at half the reaction interval. The 3D domain test misses nearly all of them: it ran 240 time units with no measured relaxation time, in a sphere small enough to press its three domains together. Each report now carries this grade itself. A research-scale version exists and has not been run (`--scale research`): for the scan, 16 replicates, a burn-in of 5.3 residence times and a companion run at half the reaction interval; for the domain test, a 128 kb chain among about 2,850 inert filler beads (`chromatin_studio/surroundings.py`), a weaker attraction so that clusters form and dissolve, every arm run for ten estimated relaxation times from one equilibrated state, and companion runs with a 10 $k_BT$ core, in a doubled environment and at half the time step. The method and the positive and negative controls below stand; treat the effect sizes as provisional.

**The question.** A central use of the model is to ask how much one region of a chromosome segment changes another. Does deleting this CTCF site change loops 300 kb away? Does erasing one domain change the contacts between two others? Two separate simulations answer this badly, because they differ by thermal noise far more than by a small effect.

**The readout** (`chromatin_studio/influence.py`, `python -m chromatin_studio.influence`). One model is brought to steady state and then copied. One copy is the **baseline**. One is a **control** in which nothing is changed. Each further copy receives one perturbation. All copies start from the same state and, in 3D, receive the same thermal noise bead by bead. Every copy is sampled the same way, and the readout reports *perturbed minus baseline* for every genomic bin, every gene and every watched pair of regions. This is repeated for independent replicates. Each entry gets a mean, a standard error, a p-value (one-sample t-test of the paired differences) and a false-discovery rate (Benjamini–Hochberg within one observable). The control copy goes through the same test, so every report states how many entries pass when nothing was changed. The result is one matrix per observable: rows are perturbations, columns are regions.

Perturbations: delete or add a CTCF site; write or erase a mark over a region and optionally hold it; open or close nucleosomes; switch an enhancer off or change its gains; change the rates of a gene, a protein or cohesin. Observables: marks, occupancy, bound proteins, cohesin legs, loop coverage, contacts per bead, radial position, compaction, contacts with the perturbed region, contacts between watched region pairs, and per gene the ON fraction, nascent and mature RNA and the initiation rate. Sampling only reads the state. The plain engine, the presets and seed replay are unchanged; the paired engine with one random stream reproduces the plain engine bit for bit (tested).

**How long do paired copies stay together?** Not long. In a 600-bead development test, two copies with the same noise that differed by one displacement of $10^{-6}$ bond lengths drifted apart five- to tenfold every 8 time units (from $5\times10^{-8}$ to $2\times10^{-4}$ within 64 time units), so they are unrelated after roughly 100 time units. Shared noise therefore removes the noise of the first response; later, a pair is two independent futures of one starting conformation. For 1D processes on frozen coordinates (loop extrusion alone), copies separate at the first differing reaction, and the samples are long time windows instead. **[Assumption]** Windows of about ten cohesin lifetimes are treated as independent samples.

**Test 1: delete each CTCF site** (`region_influence`, case `ctcf_scan`). The 2 Mb loop-extrusion model of Jusuf et al. (2026) has 14 CTCF sites. Each was deleted in turn, with coordinates frozen so that only extrusion acts (8 replicates, 320,000 reaction intervals each, 128 window samples per entry). Known in advance: stalled cohesin legs must disappear at the deleted site, and the control must be clean. Found: every deletion removes between 0.01 and 0.44 legs from its own 20 kb bin (mean 0.23); **12 of 14** pass the false-discovery rate there, and **0** control entries pass. The size of the loss follows the site's capture probability (rank correlation 0.98): the 2 deletions that do not pass are the sites with capture probability 0.1, which hold few legs to begin with. Loop coverage (the fraction of beads inside a cohesin loop) changes in 56 entries, 42 of them within 100 kb of the deleted site and the farthest at 746 kb. At a false-discovery rate of 0.1 about one in ten of these is expected to be false, so a single distant entry is not evidence of long reach.

![**Influence matrix of the CTCF scan.** Each row is one deleted CTCF site (tick), each column a 20 kb bin; colour is perturbed minus baseline, dots mark entries that pass a false-discovery rate of 0.1. Left: cohesin legs. Middle: loop coverage. Right: mean absolute change of loop coverage against distance from the deleted site, with the control arm (one arm, independent random streams) for comparison. Numerical evidence; reduced units; `region_influence` standard run, 2026-12-25 (preliminary).](figures/influence-ctcf.svg){#fig:influence-ctcf width=100%}

**Test 2: erase one of three sticky domains** (case `domain_coupling`). A 240-bead 1 kb chain carries three 30 kb domains A, B and C whose mark attracts itself (0.6 $k_BT$ per bead pair, 20 kb gaps). After 240 time units of equilibration the domains have not always found each other: A and B share a cluster in 7 of 8 replicates and all three in 5 (more than 20 bead pairs in contact). The mark of A, then of B, is erased and held (8 replicates, 240 time units after the perturbation). Known in advance: the erased domain loses contacts (2 of 2 found; 0 control entries pass). Erasing A removes 190 of 204 contacts between A and B. The untouched pair is the interesting one, because a change there would be a third-party effect: one region changing the relation between two others without touching either. Contacts between B and C change by -0.5 ± 4.4 from 155 when A is erased (p = 0.91; does not pass the false-discovery rate), and contacts between A and C change by -14.4 ± 12.4 from 114 when B, the middle domain, is erased (p = 0.28; does not pass). Neither passes: this run detects no third-party effect. Its errors say how large one would have had to be, about three standard errors, so roughly 37 bead pairs. The spread comes from the starting arrangements, which differ between replicates: B and C touch in 5 of 8 baselines and A and C in 5.

![**Erasing one sticky domain.** Left: change of contacts per bead along the chain. Middle: change of contacts between each pair of domains, with the twin control. Right: the untouched pair over time. Error bars ±1 SEM over replicates. Numerical evidence; reduced units; `region_influence` standard run (preliminary; domains not equilibrated).](figures/influence-domains.svg){#fig:influence-domains width=100%}

**What it means.** The readout finds effects that are known in advance and keeps its control clean (4 of 4 checks). Its values are properties of the configured model in reduced units, not measurements. The 3D test is short (240 time units); rearrangements that need longer are not sampled, so a missing effect there is not evidence of no coupling. A scan of enhancers and genes on the full `coarse_1kb` model costs about 13 to 22 ms per step per copy on one CPU core and has not been run.

## Can cross-region results be trusted? Strand crossing

**Status: preliminary.** Short runs on a cloud CPU (2026-12-25, NumPy engine): 2 replicas of 1,280 time units, no measured relaxation time, no run at half the time step or with a doubled chain. That crossing happens at 3 $k_BT$ and stops at 10 $k_BT$ is a robust observation (3,756 events against none); the rate, its slope and the 14% swelling are provisional, and the mixing question is open, as stated below. The research-scale version (`--scale research`, not yet run) follows each chain for two relaxation times of the whole 600-bead chain (about 600,000 time units, 500 times longer), with 8 replicas, and tests the crossing rate at half the time step, in a chain twice as long and from a start that is not a territory. It runs on the compiled CPU engine (Section 8), which takes about 0.05 ms per step for this chain against 1 ms for the NumPy engine.

**The question.** The 1 kb chain uses the bounded soft core of Jusuf et al. (2026): two beads that overlap completely cost only 3 $k_BT$. Two stretches of chain can therefore pass through each other. In a cell this needs topoisomerase II. Equilibrium statistics of a linear chain do not depend on crossing, but the time for regions that start apart to share space does (Rosa and Everaers 2008). How often does it happen, and does it matter?

**The measurement** (`strand_crossing`; counter in `chromatin_studio/topology.py`). The counter looks at every pair of non-adjacent bonds between two consecutive steps and finds the moment, if any, at which the two segments intersect, assuming straight-line motion within the step. It only reads positions. A 600-bead bare chain was started as 4 genomic blocks in separate, overlapping compact territories and run for 1,280 time units at four core heights (2 replicas each; crossings counted every step in 5 windows of 4,000 steps).

| Core height ($k_BT$) | Estimated barrier ($k_BT$) | Crossings per bond per time unit | Of which ≥ 10 kb apart | Intermixing index at the end | Bead MSD at the end |
|---|---|---|---|---|---|
| 3 | 2.8 | 0.039 (3,756 events) | 0.0071 | 0.26 ± 0.03 | 21.7 |
| 6 | 5.3 | 0.0018 (177 events) | 0.0008 | 0.33 ± 0.02 | 18.6 |
| 10 | 8.2 | none in 95,840 bond × time units (below 3e-05) |  | 0.32 ± 0.09 | 20.1 |
| 30 | 17.4 | none in 95,840 bond × time units (below 3e-05) |  | 0.36 ± 0.05 | 19.1 |

At the default core a bond is crossed 0.039 ± 0.005 times per time unit. With the provisional 1 kb clock (3.40 ms per unit, *needs review*) that is about **12 strand passages per kb per second** (10 to 20 over the clock's range). The model has no topoisomerase; this is thermal passage through a soft core, a property of the chosen potential, not a measured rate. 61% of the bond pairs that crossed within a counting window ended it on the other side. Doubling the core to 6 $k_BT$ lowers the rate 21-fold (slope -1.22 per $k_BT$ of estimated barrier; thermal activation predicts −1, and the barrier is only a geometric estimate). At 10 $k_BT$ and above no crossing was counted in 95,840 bond × time units, at least 1,252-fold fewer than at the default (95% bound).

**Does it change mixing?** Not measurably in this run. The intermixing index (0 for separate blocks, 1 for random mixing) did not rise at any core height: averaged over the first and the last five samples it was 0.32 and 0.29 at 3 $k_BT$, and 0.42 and 0.38 at 30 $k_BT$. The 30 $k_BT$ chain sits higher from the first sample on, probably because harder beads make fewer close contacts inside a block; that is packing, not mixing. Bead displacements are alike (between 19 and 22 bond lengths² at the end). The run lasts 1,280 time units, while a 150-bead block needs about 10,000 to relax, so this run cannot show the slow effect that crossing is expected to have on territories. The `long` scale of the study (6 million steps) is sized for that question and has not been run.

![**Strand crossing.** Left: crossing rate against the estimated barrier, with the thermal-activation line through the default core. Middle: intermixing of four genomic blocks that start in separate territories. Right: bead mean-square displacement. Numerical evidence; reduced units; `strand_crossing` standard run, 2026-12-25 (preliminary).](figures/trust-crossing.svg){#fig:trust-crossing width=100%}

**What it means.** With the default core the chain is effectively a phantom chain on the time scales of interest: a kilobase is crossed about 12 times per second. Results that rest on equilibrium structure are unaffected. Results that rest on how fast distant regions meet, or on territories persisting, depend on this choice and should be repeated with a higher core before they are trusted. A core of 10 $k_BT$ stops crossing on these time scales, but it also swells the chain: the mean-square distance at 16 kb is 14% larger than with the default core. Adopting it would therefore change the calibrated chain statistics and the clock, and is an open choice (3 of 3 checks pass).

## Can cross-region results be trusted? Environment size

**Status: preliminary.** Short runs on a cloud CPU (2026-12-25, NumPy engine): 2 replicas of 1,200 time units per size. No relaxation time was measured in them. A trial of the new recording shows why that matters: the separation vector of two beads 8 kb apart inside a 240-bead chain kept its correlation for about 450 time units, eight times its own Rouse time (a trial of 1,200 time units, too short to count as a measurement; the Sox2 locus runs of Section 11 show the same). Part of every separation is carried by the slow modes of the whole chain. The onset separations below (7 to 48 kb) are therefore not equilibrated in these runs, and the numbers stand as first estimates: the direction (a small sphere shortens distances and raises distant contacts) is not in doubt, the onset values and the 0.54 constant are provisional. The research-scale version (`--scale research`, not yet run) runs 5 + 10 relaxation times of a 64 kb separation per replica, equilibrates the 250- and 500-bead chains as whole chains for the saturation check, uses 8 replicas from two kinds of start and a half-time-step case, and grades every size against the relaxation time it measures.

**The question.** The 1 kb presets hold one chain alone in a sphere at volume density 0.3. There are no periodic images, by decision: images would let distant regions interact artificially. But a chain in a sphere feels the wall. Two loci far apart along the chain cannot be further apart in space than the sphere allows. From which genomic separation does this change the answer, and how much chain must be simulated to avoid it?

**The measurement** (`environment_size`). The same bare chain was run at 250, 500, 1,000, 2,000 beads, each in its own density-0.3 sphere (2 replicas, 1,200 time units each), and compared with the project's largest run, one 70,000-bead chain (two trajectories of 351,000 time units; summary in `references/large-chain/`). In that chain the mean-square distance per kb rises to a plateau of 2.00 bond lengths² per kb near 100 kb and is 10% below it at 448 kb, where its own wall takes over.

| Beads (kb) | Sphere radius | Beads within 1.5 of the wall | Distances 10% short beyond (kb) | Contact floor between distant loci |
|---|---|---|---|---|
| 250 | 5.8 | 57% | 7 | 1.5e-02 |
| 500 | 7.4 | 52% | 18 | 7.5e-03 |
| 1,000 | 9.3 | 40% | 30 | 3.9e-03 |
| 2,000 | 11.7 | 33% | 34 | 2.0e-03 |
| 70,000 (reference) | 38.2 | 12% | 448 | 1.9e-05 (measured at 1 Mb) |

Locally nothing changes: up to 4 kb every chain agrees with the reference to within 4.5%. Beyond the onset separation in the table, distances stop growing and the contact probability stops falling: any two distant loci of a short chain touch with the probability of two independent points in the sphere, which for a 2 Mb chain is about 100 times the reference value at 1 Mb.

**A rule of thumb.** Distances fall 10% short once the unconfined mean-square distance reaches about 0.54 of the sphere radius squared (per size: 0.34, 0.61, 0.66, 0.48; the spread, 0.59, is larger than the 0.5 allowed, so the constant is rough). Applied to the 70,000-bead chain this predicts an onset at 398 kb against 448 kb measured (pass). It implies that one chain in its own sphere is undistorted up to about 37 kb at 2,000 beads, 173 kb at 20,000 and 398 kb at 70,000, and that keeping 100 kb, 300 kb and 1 Mb undistorted needs about 8,800, 46,000 and 280,000 beads. The cost grows as the separation to the power 3/2.

**What did not pass.** Far apart along the chain, two loci should behave as two independent points in the sphere, with a mean-square distance of (6/5) of the radius squared. The chains give 1.20, 1.41, 1.07, 1.11 times that value (allowed: within 0.15 of 1), so the 2 shortest fail. The soft wall is not the cause: in a 250-bead chain 7% of the beads sit outside the nominal radius, by 0.4 bond lengths on average, and the mean-square radial position is 0.86 of that of uniform filling (separate short measurement), which would lower the ratio, not raise it. Two explanations remain and these runs cannot tell them apart: separations above about 50 kb are not equilibrated in runs of this length, so each size contributes little more than its 2 starting walks there; or the two halves of a short self-avoiding chain in a small sphere keep apart, in which case the independent-points formula does not apply to short chains. The onset rule also fails its own consistency check (see above). No tolerance was changed. 7 of 10 checks pass.

**Do free beads stand in for more chain?** One case surrounds a 250-bead chain with 1,750 free beads of the same size in the sphere of a 2,000-bead chain. Its distances fall 10% short beyond 48 kb, against 7 kb for the same chain alone. At 32 kb it has a mean-square distance of 63.2, against 61.5 for the unconfined chain and 37.9 for the same chain alone in its sphere. At this separation the chain among free beads matches the unconfined chain within 10%. This is one case with one short chain; it says free beads at the same density can fill the environment, not how the contact floor behaves, which the larger sphere sets.

![**Environment size.** Left: mean-square distance per kb against separation for each chain length and the 70,000-bead reference. Middle: contact probability, with the floor for two independent points. Right: the separation at which distances fall 10% short, against sphere radius. Numerical and analytical evidence; reduced units; `environment_size` standard run, 2026-12-25 (preliminary).](figures/trust-environment.svg){#fig:trust-environment width=100%}

**What it means.** A 2 Mb model on its own answers questions about loci up to a few tens of kb apart as the large chain would. Beyond that, its distances and above all its background contact level are set by the sphere, not by the chain: an influence measured between regions hundreds of kb apart in a small sphere includes contacts that a large environment would not produce. Whether the large equilibrium chain is itself the right target at megabase separations is a separate question for data (contact maps), not answered here.
