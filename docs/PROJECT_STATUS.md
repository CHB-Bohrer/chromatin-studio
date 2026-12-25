# Chromatin Studio project status

Last reviewed: **2026-12-25**. Application: **0.10.0**. Configuration format: **0.1**.

The application is a functioning local research prototype with a visual model builder, coupled simulation, live inspection, tests and an editable tutorial. The latest completed feature work is the 1 kb bead interior: nucleosome sites inside each 1 kb bead, with the 1 kb model as the default. The current development task is preparing the project for sharing and making its state understandable to future contributors.

The production presets remain in **reduced units**. No accepted empirical length/time fit, full-model GPU performance validation, 20 Mb nucleosome-resolution run or complete published-figure reproduction has been completed. These are unfinished milestones, not hidden capabilities.

## Cross-region studies: research scales, reports that grade themselves, surroundings (2026-12-25, later)

Reason: the owner asked for research-grade simulations after noticing that the three studies of the entry below finished within an hour while the live-cell polymer runs took days. The observation is right: those runs covered about 1,200 time units with 2 to 8 replicas, which equilibrates separations of a few tens of kb at most.

- **The results of the entry below are now labelled preliminary**, in the reports themselves, the paper (Sections 0, 10, 12, 13) and the status pages. Re-analysed with the shared grading (`chromatin_studio/sampling.py`, standard version 1; no rerun): `environment_size` preliminary (no time series recorded, 2 replicas); `strand_crossing` preliminary for the crossing rate and for mixing (2 replicas, no relaxation time, no time-step or size check); `region_influence` CTCF scan preliminary on two criteria only (burn-in 4.27 residence times against 5; no run at half the reaction interval) and the domain test preliminary on nearly all. Check outcomes are unchanged (7/10, 3/3, 4/4). No tolerance or expected value was changed.
- **Owner's decision (2026-12-25, decision card):** keep the 3 kT core and the fitted clock; give regions of interest surroundings (more chain or filler beads); repeat key cross-region results once at 10 kT as a check.
- **Surroundings** (`chromatin_studio/surroundings.py`, PR 25, contract section): `with_surroundings(config, particles | separation_beads=)` puts the chain among inert filler beads in a larger sphere at the presets' density; the sizing rule is the preliminary onset estimate (constant 0.54, range 0.34 to 0.66). The size thresholds of 4,000 beads and 6,000 particles are advisory warnings and were not changed. Shared with the Sox2 locus work.
- **Research scales** (`--scale research`; `components/run_sizing.py` holds the sizing, the engine choice and the recorder; contract section added). Existing scales reproduce their earlier numbers exactly (smoke runs of `environment_size` and `strand_crossing` compared value by value before and after).
  - `environment_size`: 250, 500, 1,000, 2,000 beads and the filler case; burn-in 5 and production 10 relaxation times of a 64 kb separation sized from measured relaxation times (see the sizing bullet below; the first version used a placeholder, tau = 14 s² time units, and the free Rouse time for whole chains), whole-chain equilibration for 250 and 500 beads, 8 replicas from two kinds of start, a half-time-step case. The saturation check is now applied only where the run was sized for the whole chain.
  - `strand_crossing`: four core heights, 600 beads, two Rouse times of the whole chain per run (about 608,000 time units), 8 replicas; companion cases at the default core for half the time step, a doubled chain and a non-territory start. The crossing rate and territory mixing are graded separately (steady state; followed relaxation).
  - `region_influence`: CTCF scan with 16 replicates, burn-in 5.3 residence times and a companion at half the reaction interval. Domain test redesigned as independent arms (`domains.design: "arms"`): 128-bead chain, three 16 kb domains, attraction 0.45 kT, about 2,850 filler beads sized for the 48 kb A-C separation, every arm run from one equilibrated state with its own noise on the compiled engine; companions with a 10 kT core, doubled surroundings and half the time step. A new check with a size, stated before any research-scale run: erasing A must remove at least a fifth of the A-B contacts.
- **Every report grades itself**: `summary.sampling` (and `summary.sampling_results` where a study has two results), first finding of the report. Checks carry standard errors where replicas allow (onset-law errors by resampling whole replicas with a fixed analysis generator).
- **Engines.** The two bare-chain studies and the domain test can run on the compiled CPU engine or, for bare chains, the native OpenMM engine. Measured in the cloud with other jobs running (one core, bare 1 kb chain): compiled 0.05 ms per step at 600 beads and 0.2 ms at 2,000, against about 1 and 2.9 ms for NumPy. The native engine was exercised on OpenMM's CPU platform only; **nothing here ran on a GPU**.
- **Exact continuation inside each run** (added the same day at the coordinator's request, because a 12-hour run that restarts from zero is fragile; PR after 28): `checkpoint_dir` and `checkpoint_minutes` on the research scales, class `RunStore` in `components/run_sizing.py`. The burn-in and the sampling are both covered; the domain test saves inside every arm. Evidence: 6 tests in `tests/test_research_scales.py` (`CheckpointTests`): runs stopped 2 to 4 times (inside the burn-in, inside the sampling, at the end of an arm) return the uninterrupted run's result bit for bit, for `environment_size` on the NumPy and compiled engines, `strand_crossing` and the domain test on the compiled engine; changed settings and the native engine are refused; without a folder no file is written. Same machine and libraries only: a run continued on another machine is statistically, not numerically, the same. Not covered: the CTCF scan (seconds per replicate), the native OpenMM engine.
- **Sizing of `environment_size` from measured relaxation times** (same day, before any research-scale run). Measurement by the shared-standard session: bare 1 kb chain, 2,000 beads in its density-0.3 sphere, dt 0.004, compiled engine, 4 runs of 80,000 time units (first 20,000 discarded), 1/e time of the separation-vector autocorrelation. Resolved: 227, 853, 1,573, 3,118 time units at 5, 10, 14, 20 kb; fit tau = 10.8 s^1.89, about 20 times the Rouse time of the separation. Not resolved: 8,900, 16,000, 24,000 and about 33,000 at 35, 50, 80, 125 kb; the sphere caps the time near 25,000 to 35,000. The research scale now takes the smallest of three estimates, times a margin of 1.5: the law at 64 kb (`tau_law` [10.8, 1.89]), the sphere's cap (`cap_law` [189, 0.667]: 30,000 time units for 2,000 particles, scaled as the squared sphere radius; this gives 10,300 for 400 beads, twice the 4,900 another session measured in a denser sphere, so it errs long where runs are cheap) and the free Rouse time of the whole chain. Planned relaxation times: 11,300 (250 beads), 17,900 (500), 28,400 (1,000), 42,000 (2,000 and the filler case); each run records `sized_from`. These are estimates: for 1,000 beads and for whole chains of 250 and 500 no measurement exists, and the report grades every case against the time it measures itself. Cost at the speed timed on the PC (0.27 ms per step for 2,000 beads on one shared core, one case, 590 s): about 240 core-hours, up to 12 hours per run. The free Rouse time would have made the 500-bead case 12 times longer than its cap suggests, and the placeholder law the 2,000-bead case 1.4 times longer.
- **What ran in this session**: miniature trials of each research scale (minutes, to test the pipeline) and 21 new tests. The trials are not evidence. Two things they showed, to be confirmed by real runs: the separation vector at 8 kb inside a 120- to 240-bead chain kept its correlation for about 450 time units, eight times its Rouse time (so runs sized from Rouse times are too short; the Sox2 session found the same); and with a 10 kT core the sticky domains of the trial touched about ten times less often than with 3 kT.
- **Evidence of the code**: `python -m unittest discover -s tests`: 449 tests OK, 8 skipped before merging main; 457 OK, 8 skipped on the merged tree (cloud, numba and OpenMM CPU installed). `node --test tests/*ui.cjs`: 86 pass. With the checkpoint tests (main at PR 28 plus this change): 463 tests OK, 8 skipped; interface tests not rerun (no interface file changed).
- **Estimated cost of the research scales** (compiled engine, before timing on the PC): `environment_size` about 330 core-hours, `strand_crossing` about 80, `region_influence` about 190. Time one case first.
- **Next**: run the three research scales on the PC's CPU (requested through the home-PC session); replace the Section 10 numbers and figures with the research-scale results; then the enhancer-to-gene scan with surroundings.

## Why 1 kb and 200 bp contacts differed; new zigzag reference; research-grade tooling (2026-12-25)

**Status of the numbers: preliminary.** Short cloud runs (4 CPU cores, numba; 8 chains per model, 0.1–0.3 million steps of burn-in, 0.8 million of production). The relaxation time measured afterwards shows they cover about 1.5 relaxation times of the 1 kb chain and less of the 200 bp chain. The causes are large effects and stand; ratios beyond about 20 kb and everything with marks wait for the production runs below.

- **Finding explained** (paper Section 11, "Absolute contacts do not match", 2026-12-13: 3–4 times more 1 kb contacts at 3–5 kb, 2–10 times fewer beyond 50 kb). Three causes, all on the calibration side; the engine's 1 kb model is unchanged. (1) The 200 bp reference chain (`nucleosome_unit` mechanics, persistence 2 bonds) is too stiff: 1 kb spans 37 nm against 22 nm in the 1 kb chain, 1,800 against 650 nm² per kb at 5 kb. (2) The 1 kb chain ran at its own packing, 0.26 mM nucleosomes, against 0.34 mM for the reference. (3) The 1 kb chain's soft wall (stiffness 1) lets 17% of a 400 kb chain's beads sit outside the nominal radius; it fills 1.16 times the nominal volume.
- **New reference chain** `FINE` in `tools/calibration/contacts/chain_params.py` (old one kept as `FINE_LEGACY`): no bending stiffness, a zigzag term of 3 kT (negative bending constant, second neighbours 13 nm apart), a baseline attraction of 0.4 kT between all nucleosomes. Both numbers are tuned so that the chain read at 1 kb has the 1 kb chain's size: within 4% from 2 to 20 kb. Not matched: the first kb (19 against 22 nm) and the nearest-neighbour distance (8.7 nm against about 12 nm in cryo-ET).
- **Same volume and wall in the calibration**: `scan_contacts.py` runs the 1 kb chain at the reference's concentration behind the reference's wall (`COARSE_WALLED`); `--density 0.3 --wall native` reproduces earlier runs.
- **Result (preliminary)**: 1 kb contacts over reference contacts at 32 nm were 5.1, 4.0, 2.7 at 2, 3, 4–5 kb and 0.30–0.39 beyond 20 kb; with the new reference and the same wall they are 0.85, 1.26, 1.37 and 0.8–1.0 (errors 0.1–0.3 beyond 20 kb). Figure `cal-contacts-polymer.png`, data `docs/paper/data/contacts-polymer-match.json`.
- **Soft-core limit**: attracting particles collapse into a point above a total well depth of repulsion/2 × (σ / well radius)³: 1.26 kT for the 200 bp chains, 0.89 kT for the 1 kb chain (`chain_params.collapse_depth`; seen directly at 1.6 kT). `run_reference.py` refuses such depths; mark depths on the zigzag chain are 0.2, 0.4, 0.8 kT on top of the baseline. The old 1.2 kT reference sat 5% below the limit. Earlier 1 kb fits with ε₁ above 0.89 (1.06 at 1.2 kT) were in the collapse range of the 1 kb chain. The engine's summed bead attraction has the same limit and is not checked against it.
- **CPU backend** `chain_cpu.py` (numba, cell lists, one core per replica; forces agree with `chain_gpu.py` to 1e-7; 5 tests in `tests/test_contact_chain_cpu.py`). Runs save their state every 10 minutes and continue from it.
- **Research-grade tooling** (standard: `docs/RESEARCH_GRADE.md`, checks: `chromatin_studio/sampling.py`): `relaxation.py` measures tau(s); `polymer_grade.py` and `reference_compare.py` grade the unmarked comparison and the marked reference (halves, split R-hat, second start, half time step, doubled chain); `production.py` runs all cases in order of importance and is restartable.
- **Measured relaxation times**, 1 kb chain, 400 kb sphere, stiff wall, 8 chains of 8 million steps: 24,000 steps at 5 kb, 80,000 at 10 kb, 220,000 at 20 kb, 548,000 at 50 kb, 616,000 at 100 kb (time to 1/e of the vector autocorrelation). Contacts per bead: about 9,000 steps, no drift. 200 bp zigzag chain, short check (4 chains of 200 kb, 2.4 million steps): 59,000 steps at 2 kb and 225,000 at 5 kb (resolved; 9.4 times the 1 kb chain at 5 kb), not resolved from 10 kb on. The slowest time of the 400 kb reference, about 5.5 million steps, is an estimate from that factor.
- **1 kb chain against Micro-C** (bare chain, preliminary): the sphere sets 50–500 kb (flat with the wall, −1.5 without); the contact radius matters below 10 kb (radius 2 beads is closest, radius 3 saturates); the 3 kT core makes pairs 5–50 kb apart meet 0.3–0.4 times as often as in an ideal chain of the same size, 0.15–0.2 steeper in exponent. Micro-C's −1.15 and −0.87 are shallower than any bare chain and need extrusion at steady state. No change to the 1 kb defaults (the owner keeps the 3 kT core, 2026-12-25).
- **Not done**: production runs (`python tools/calibration/contacts/production.py --out <runs_dir>/contacts-research-grade`, 1,000–3,000 core-hours with the estimated 200 bp relaxation time, at the 0.15–0.4 ms per chain-step and core seen in the cloud; the first two cases measure both on the machine; needs numba); the engine's 200 bp presets still use the stiff chain (no zigzag term in the engine; the 200 bp clock was fitted with that stiffness); `segments.py`, `validate_combos.py` and `environment.py` results are from the stiff reference and are kept as such.

## Influence between regions; strand crossing and environment size measured (2026-12-25)

- **Influence readout** (`chromatin_studio/influence.py`, `python -m chromatin_studio.influence run|analyze|show`; contract section added). One equilibrated state is deep-copied into a baseline, a control arm and one arm per perturbation; in 3D the arms receive the same thermal noise bead by bead (`PairedSimulation` draws it from its own stream; with one stream it reproduces `Simulation` bit for bit, tested on `coarse_1kb` and `phase_separation`). Output: one matrix per observable (rows perturbations; columns genomic bins, genes or watched region pairs) with difference, SEM, t-test p, Benjamini-Hochberg q and the count of control-arm entries that pass. Perturbations: remove/add a CTCF site, set/erase a mark (optionally held), open/close nucleosomes, disable or retune a regulatory region, gene, protein and cohesin rates. `engine.py`, presets and seed replay are unchanged.
- **Limits of pairing** (development measurement on 600 beads, not a study): a 1e-6 displacement grew 5- to 10-fold per 8 time units, so arms are unrelated after about 100 time units; later a pair is two independent futures of one starting conformation. Per-replicate t-tests with 3-4 replicates passed nothing after FDR; the 1D scan therefore uses long time windows as samples (`sample_unit: window`, an assumption of independence stated in the report).
- **`region_influence`, standard scale (4 of 4 checks, numerical).** CTCF scan (Jusuf 2026 2 Mb extrusion model, frozen coordinates, 8 replicates, 128 window samples): each deletion removes 0.01 to 0.44 cohesin legs from its own 20 kb bin; 12 of 14 pass FDR 0.1 there; 0 control entries pass. Loop coverage changes in 56 entries, 42 within 100 kb, farthest 746 kb (about one in ten expected false). Three sticky domains in 3D (240 beads, 8 replicates, 240 time units): erased domains lose contacts (2 of 2 found, 0 control entries pass); third-party effect on the untouched pair: B-C -0.5 ± 4.4 of 155 contacts when A is erased (p = 0.91, does not pass FDR), A-C -14.4 ± 12.4 of 114 when B is erased (p = 0.28, does not pass). After the 240-unit burn-in A and B share a cluster in 7 of 8 baselines and all three domains in 5, so replicates differ far more than paired arms; no third-party effect is detected at this run length, which is not evidence that there is none.
- **`strand_crossing`, standard scale (3 of 3 checks, numerical).** Counter in `chromatin_studio/topology.py` (continuous collision of bond pairs, read-only). 600-bead bare 1 kb chain, 1,280 time units, 2 replicas per core height. Default 3 kT core: 0.039 ± 0.005 crossings per bond per time unit (3,756 events), 0.0071 between bonds at least 10 kb apart; with `KB1_CLOCK` (needs review) about 12 per kb per second (10-20). 6 kT: 0.0018 (21-fold fewer). 10 and 30 kT: none in 95,840 bond x time units (below 3.1e-05, 95%). Territory mixing and bead MSD show no difference between core heights within this run, which is far shorter than a block's relaxation time; the `long` scale is defined for that and not run. A higher core swells the chain (R^2 at 16 kb +14% at 10 kT), so adopting one changes the calibrated statistics and the clock.
- **`environment_size`, standard scale (7 of 10 checks, numerical and analytical).** Bare chain alone in its density-0.3 sphere against the 70,000-bead chain (`references/large-chain/chain-70k-statistics.json`, computed from three frames of the clock runs). Distances agree up to 4 kb and fall 10% short beyond: 250 beads 7 kb, 500 beads 18 kb, 1,000 beads 30 kb, 2,000 beads 34 kb; 70,000-bead reference 448 kb. Rule of thumb: onset where the free mean-square distance reaches 0.54 R^2 (per size 0.34, 0.61, 0.66, 0.48); it predicts 398 kb for the reference. Implied: 2,000 beads undistorted to about 37 kb, 20,000 to 173 kb; keeping 100 kb, 300 kb and 1 Mb needs about 8,800, 46,000 and 280,000 beads. Long-range contact floor of a 2 Mb chain alone is about 100 times the reference value at 1 Mb. Crowder case (250 beads among 1,750 free beads): onset 48 kb against 7 kb for the chain alone; at 32 kb its mean-square distance is within 10% of the unconfined chain (63.2 against 61.5; 37.9 alone). One case, one short chain. Failed: 250 beads: long-range R^2 over (6/5) R_sphere^2; 500 beads: long-range R^2 over (6/5) R_sphere^2; Spread of R^2_free(s*) / R_sphere^2 over chain lengths (s*: 10% drop). The long-range saturation ratio is above 1 for the short chains. Not resolved: separations above about 50 kb are not equilibrated in 1,200 time units (two starting walks per size), or the halves of a short self-avoiding chain keep apart in a small sphere. The soft wall was measured separately and is not the cause (250 beads: 7% of beads outside the nominal radius by 0.4 on average; mean-square radial position 0.86 of uniform filling). No tolerance was changed.
- **Evidence view (auto):** heat-map figures (`core.matrix`), used for the influence matrices; checked on a real capture of a separate local instance.
- **Provenance.** Cloud container, 4 CPU cores, NumPy engine, no GPU; run data stayed outside the repository and only the collected reports are in `docs/paper/data/`. The reports carry "code changed since the run": `core.py` gained the `matrix` helper while the crossing and environment runs were in progress, and the influence study's figure labels and notes were reworded while its run was in progress. No `simulate()` changed after launch.
- **Checks run this session:** `python -m unittest discover -s tests`: 359 tests run, 351 pass, 8 skipped (platform-dependent, no GPU); after merging `main` with the fast engines (PR 22), 380 run, 372 pass, 8 skipped (the compiled-engine tests run with numba installed); after merging the Sox2 locus as well (PR 23), 390 run, 382 pass, 8 skipped; `node --test tests/*ui.cjs`: 86 pass. Paper rebuilt (Section 10 gained three subsections and four figures).
- **Agrees with the Sox2 locus pilot of the same day** (`docs/SOX2_LOCUS.md`, separate session): in its 2,000-bead runs the mean-square distance at 125 kb is 69,000 nm² against 74,000 nm² for two random points in the sphere, the saturation this study predicts beyond its 34 kb onset. Its `flank_kb` option (the locus inside a 4,000-bead chain) is one form of the larger environment discussed here.
- **Independent of the binding tables.** None of the three studies uses protein binding or residence times (bare chain, extrusion on frozen coordinates, mark attraction), so the refit of the 1 kb binding tables under way on 2026-12-25 does not touch these numbers. The crossings-per-second figure does depend on `KB1_CLOCK`.
- **Not done.** No regulatory (enhancer, gene) influence scan on `coarse_1kb`: about 13-22 ms per step per arm on one cloud core. No `long` scale of either trust study. No GPU run. Nothing here is compared with a measurement.
- **Next concrete step.** Decide the soft-core height (3 kT as in Jusuf 2026, or about 10 kT without crossing, with a refit of chain statistics and clock) and the environment for the 2 Mb region of interest; then rerun the three studies on the PC from the merged code so their reports carry no change flag and appear in the Evidence folder.
## Fast engines, exact restart and a long-run driver (2026-12-25)

Asked for: 1 kb simulations that reach hours of real time. Cloud session, 4-core CPU, no GPU; one GPU check was run on the home PC by a separate session (below). Guide: [FAST_ENGINES.md](FAST_ENGINES.md).

**Completed behavior**
- `compiled.py`: the complete model with every force and the integrator in one compiled CPU loop (numba, one thread, double precision). `openmm_coupled.py`: the same with every force as a native OpenMM force. Both keep the reference `advance_reactions` unchanged and call it once every `reaction_interval` (K) mechanics steps for the interval K·dt (`coupled.py`). K = 1 is the reference order; K > 1 is a numerical parameter.
- `checkpoint.py`: exact restart files (complete state, hash-checked, refuses changed source or libraries unless asked). `longrun.py`: `python -m chromatin_studio.longrun`, resumable runs with periodic checkpoints and a bounded summary file.
- Reference engine: the per-bond release factor reads one bead instead of every site (same values; binding step 4.0 → 2.1 ms), and unpickling re-keys cohesin barrier outcomes. No preset's seed replay changed: all 15 presets give the same positions, bonds, marks and generator state as `main` after 25–80 steps.

**Evidence (numerical checks of one implementation against another; nothing here is a comparison with experiments)**
- Forces against `Simulation._mechanics` at the same state: compiled kernel ≤ 2e-15 relative on all 15 presets and with reservoir pools, hybrid pools and lamina tethers; OpenMM coupled engine ≤ 3e-15 on the Reference platform (15 presets measured; six presets plus pools and tethers in the tests). Substep rule equal on all presets. Pair lists: same trajectory to 2e-15 with and without list margins.
- Same statistics as the NumPy engine (`tools/fast_engine/equivalence.py`; replica means of 8–19 time-averaged observables, largest |z| in brackets): `coarse_1kb` 8 replicas × 4,000 steps, K = 1, 4, 16 (2.1, 2.5, 3.0); `nuclear` 32 × 5,000 (1.0, 0.7, 1.4); `epigenetic` 32 × 5,000 (0.8, 1.2, 1.6); hybrid-pool model 32 × 6,000 (1.3, 2.4, 1.5); `nucleosome_transcription` 24 × 4,000, K = 1, 4 (2.2, 1.7); `phase_separation` 16 × 2,000, K = 1, 4 (1.3, 1.2; includes the number of protein contacts in the condensate). No observable beyond the 3.5 threshold. `nuclear` with an ellipsoidal envelope and lamina tethers, 16 × 3,000, K = 1 (1.4). OpenMM coupled engine on OpenMM's CPU platform against NumPy: `nuclear` 16 × 3,000 at K = 1 and 4 (2.1, 1.8) and the tethered model at K = 1 (1.9).
- Reaction interval against K = 1 on the compiled engine: `coarse_1kb` 24 × 6,000 steps, `epigenetic` and the hybrid-pool model 48 × 8,000. K = 4 and K = 16: largest |z| 2.2, no trend. K = 64: bound HP1 +4%, bound p300 +8%, protein mobility −3% (z −2.8) on `coarse_1kb` and protein mobility +9% (z +2.8) on the hybrid-pool model. With the placeholder rates K up to 16 is indistinguishable from 1 at a few percent; 64 is not recommended.
- Restart: stopped-and-continued equals uninterrupted, bit for bit, for the NumPy engine (six presets, a leaky-barrier model), the compiled engine (four models, also stopped inside an interval, and through the driver) and the OpenMM engine on the Reference platform (also after its link cutoff grew; the cutoff of a link force now grows by half when a link passes 80% of it, found when lamina tethers stretched a cohesin loop past 30 kT). OpenMM CPU platform: not identical (1e-9 after 38 steps).
- Speed, `coarse_1kb`, one cloud core per run with four runs side by side: NumPy 26–34 ms per step; compiled 10–11 (K = 1), 2.9–3.1 (K = 4), 1.2 (K = 16), 0.8 (K = 64). At the provisional clock (3.40 ms per unit, 2.6e8 steps per hour of polymer time): 80–100 days per hour on NumPy, about 9 days at K = 4 and 4 days at K = 16. The clock is not accepted and protein rates are not in seconds.
- Tests: 21 new (`tests/test_fast_engines.py`). Python suite 346 passed, 8 skipped (GPU devices and polychrom absent). Node interface tests: 85 of 85 pass.

**Not done, not claimed**
- **GPU: one check, no statistical comparison.** One check has run on a GPU (2026-12-25, RTX 2060, CUDA, mixed precision, OpenMM 8.6.1 development build, source commit f83d763; one run of `tools/fast_engine/gpu_check.py` while another job used the second GPU of the same PC), run on the home PC by a separate session and reported here, not run in this session. Forces within 7.9×10⁻⁶ (relative) of the reference on all 15 presets; continuation from a checkpoint identical in one test (`coarse_1kb`, K = 4, 400 steps); `coarse_1kb` total 11.7 / 3.7 / 1.2 / 0.57 ms per step at K = 1 / 4 / 16 / 64 (device 0.33–0.77 ms per step, host reaction step 8–11 ms per call, one run of 3,200 steps each); the link interaction group was slower at every interval. So for ~2,000 particles the GPU is no faster than the compiled CPU engine: the Python reaction step limits both. The statistics of the OpenMM engine have been compared with NumPy only on its CPU platform (6–10 ms per step there). Report: `local_scratch`, `fast-engine/gpu_check_2060.json`.
- The app still runs the NumPy engine. The compiled engine uses one thread. Checkpoint exactness across different machines is not claimed.
- The Python reaction step (6–8 ms per call on `coarse_1kb`: marks 3.4, binding 2.1, substep rule 1.3) is now the main cost at small K.
- K was checked with placeholder rates only. It must be rechecked when rates are calibrated.

**Next concrete step:** make the Python reaction step faster (it now limits the compiled engine and the GPU alike), compare the OpenMM engine's statistics with NumPy on the GPU (`tools/fast_engine/equivalence.py --engines numpy openmm-coupled:1:CUDA openmm-coupled:4:CUDA --device-index N`), and install numba on the PC so a resumable `coarse_1kb` run can start with `longrun`.

## Sox2 locus in mouse ES cells: end-to-end comparison built, preliminary trial run only (2026-12-25)

Cloud session, 4 CPU cores, NumPy engine. No GPU and no OpenMM run; nothing was run on the owner's PC. Details: [SOX2_LOCUS.md](SOX2_LOCUS.md).

- **Built.** Public reference data with provenance and checks (`references/sox2/`, `references/zuin2022/`, builders in `tools/calibration/sox2-locus/` and `tools/calibration/zuin2022/`); the locus model `chromatin_studio/loci.py` (`sox2_locus_config`, preset `sox2_locus_1kb`: mm10 chr3:33.65–35.65 Mb, 22 CTCF barriers placed and oriented from ChIP-seq and motif strand, optional E–P attraction, regulation layer and neutral flanks `flank_kb`); the component study `sox2_locus` (scales `smoke`, `pilot`, `standard`, `dynamics`; nine experimental checks, all predictions, windows stated before the runs); `chromatin_studio/contact_response.py` and its fit script. Nothing is fitted to this locus.
- **What the sources turned out to be.** Zuin 2022 is an ectopic reporter on chromosome 15, not the Sox2 locus; it is used for the contact-to-activity rule. Alexander 2019's deposited tracks reproduce the printed 339 nm, but labels 14 kb apart already measure 253 nm; distances are therefore compared as mean squares above that line (56,600 ± 12,100 nm² for 111 kb), which also brings Alexander and Platania 2024 into agreement. All five tracked lines, the 14 kb one included, relax on the same slow curve, so that data set constrains dynamics poorly.
- **Evidence, pilot run: PRELIMINARY, not a result (see "Research-grade runs" below)** (experimental comparison, prediction; 4 replicas with cohesin and 4 bare, 10,000 units = 34 s each, dt 0.01, extrusion 16× compressed, raw runs from commit `4bdaedd`): 4 of 9 checks pass. Contact decay fails with and without cohesin (−1.50 and −0.43 against Micro-C −1.15 and −0.87 at 5–50 and 50–500 kb). The map, insulation, Sox2–SCR contact and control-pair checks are not tests at this length (model against itself: r 0.04 and 0.24; Sox2–SCR contact per replica 0 to 21 times expectation; pooled 11.1 against 9.5 in Micro-C, 1.4 in the bare chain). Averaged over the window, 111 kb adds 57,900 ± 800 nm² (measured pairs 56,600, 78,600, 106,000).
- **Limitation found.** The 2 Mb chain alone in its density-0.3 sphere (radius 249 nm) cannot average more than 74,000 nm² between two points; beads 125 kb apart are at 69,000–73,500. Distances at the measured separations are set partly by the sphere. `flank_kb=1000` (4,000 beads, the engine's limit) raises the limit to 118,000 nm²; not yet run beyond a smoke test.
- **Contact-to-activity rule** (mean-field fit, no simulation; 139 cell lines of Zuin 2022): the engine's linear gate fits worse than a sigmoidal rule (AIC +38 fast contacts, +110 slow contacts; Hill +0.8; regulatory steps 0). The engine was not changed; which rule to adopt is the owner's choice.
- **Checks run.** `python -m unittest discover -s tests` after merging the fast-engines work from `main`: 356 tests, OK, 18 skipped (GPU devices, OpenMM and polychrom absent in this session). `python -m chromatin_studio.validation --platform numpy`: 27 of 27. Paper rebuilt with `docs/paper/build.py`. The study ran on the NumPy engine; the compiled engine has not been tried on it.
- **Remaining.** `standard` and `dynamics` runs (CPU, hours per run) with and without flanks; vary the two numbers of the CTCF capture rule; the E–P attraction case; Region Capture Micro-C and an H3K27ac track were not reachable from the cloud.
- **Next concrete step.** Run `sox2_locus --scale production` stage 1 on the owner's PC (command in SOX2_LOCUS.md), read the measured autocorrelation times from its report, then set the final length and extend from the checkpoints. The earlier plan (`standard`, then `flank_kb=1000`, then `dynamics`) is withdrawn: those scales cannot give a converged report.
- **Added the same day: optional regulatory-steps contact response.** `contact_response: "steps"` on an enhancer region (`regulatory_steps`, `step_forward_rate`, `step_backward_rate`; sampler `transcription.sample_regulatory_steps`). The linear rule stays the default; a model without a `steps` region draws no additional random numbers, so earlier seeds replay unchanged (tested: identical positions and generator state with the field absent or set to `linear`). Evidence is numerical only: the sampler matches the closed-form occupancy of the step chain for constant and for fast contacts (within 0.02–0.03), the gate follows the completed steps, and the step count survives a saved copy. It has not been run against the Zuin cell lines and none of its rates is calibrated. The builder has no control for it; it is set in the configuration file. Regulatory steps were chosen over a Hill function by the AI sessions, not by the owner (easy to change; the default is untouched); listed in `STATUS.md` for the owner.
- **Research-grade runs (added the same day, after the owner asked for research-grade simulations and questioned runs that finish fast).** The pilot is relabelled preliminary everywhere it appears (this file, STATUS.md, SOX2_LOCUS.md, paper Section 11.7 and its figure, status.json); no number of it changed. Why it is not a result, measured: pairs 120–125 kb apart keep 60–85% of their separation vector after 16 s in those runs (a free 125 kb segment has a Rouse time of about 45 s); the 2,000-bead chain alone in its sphere holds ⟨R²⟩ at 125 kb at 65% and at 500 kb at 18% of the 70,000-bead chain; extrusion ran 16× too fast; dt 0.01. The queued `standard` run on the PC (204 s per replica, 20 s burn-in, extrusion 4× too fast, same sphere) was stopped at this session's request for the same reasons. **Built:** (1) a grade in every `sox2_locus` report, `preliminary` unless eight criteria hold (extrusion at physical speed; dt ≤ 0.004; bare-chain ⟨R²⟩ within 10% of the 70,000-bead chain at 125 kb and at the largest compared separation; ≥ 6 replicas; burn-in ≥ 5 and sampled time per replica ≥ 10 measured autocorrelation times of every compared quantity; ≥ 100 independent samples; no drift between halves), with the autocorrelation times measured from per-sample series the run now records; (2) `engine` (`numpy`, `compiled`, `openmm`) and `checkpoint_dir` in the study: exact continuation and extension of a replica; (3) scale `production`: compiled engine, reaction interval 64, dt 0.004, `time_compression` 1, 2,500-bead chain among 10,500 filler beads (`surroundings.py`, 13,000 particles), comparison limited to 125 kb (`long_range_kb`), 6 replicas, 500,000 units to start. The working values of the criteria are this study's and should follow the project-wide standard when it exists. **Evidence (numerical checks only; nothing here is a comparison with experiments):** a stopped and continued replica gives the same output as an uninterrupted one on the reference and compiled engines (tests); the autocorrelation estimator recovers a known process and reports a lower bound when a run is too short (tests); the grade fails for each criterion violated alone (tests, synthetic records); compiled against NumPy on the Sox2 model with cohesin, 16 replicas × 20,480 steps, extrusion 16× compressed, reaction interval 1, 16 and 64: largest difference 1.2 standard errors over bond length, bead mobility, loop size and radius of gyration (`tools/fast_engine/equivalence.py`, report outside the repository); the OpenMM engine ran the bare case on the CPU platform for a few steps only. Speed, one cloud core, dt 0.004: 0.26 ms per step at 2,000 beads (NumPy 3.2), 0.66 at 4,000, 2.0 (bare) to 2.8 (cohesin) at 13,000 particles; one simulated second is 73,500 steps. **Not done:** the production run itself (days per replica on the PC's CPU); a dt 0.01 check in the production geometry; any GPU timing for this model; the OpenMM engine cannot start the extrusion case (link cutoff against pre-grown loops). The filler is not chromatin, and the sizing rule's constant comes from preliminary runs: the surroundings criterion is the test. `python -m unittest discover -s tests`: 436 tests pass, 8 skipped (GPU and polychrom absent; OpenMM's CPU platforms were installed in this session); `validation --platform numpy` 27/27; no GPU in this session.

## Two GPUs reported; locations checked (2026-12-24)

- The owner said the PC now has two GPUs and asked for them to be used. This was a cloud session with read access to `Projects` only and no way to run a command on the PC: nothing was run and the cards were not inspected. No GPU result exists from this date.
- Locations in the PC's `local_paths.yaml`, checked by folder listing (not by `tools/paths.py --check`): `results_dir`, `runs_dir`, `clock_data`, `lab_notebook_dir`, `local_scratch`, `tutorial_env` and `conda_env` exist; `runs_dir` holds `bead-interior` and `1kb-clock`. `project_dropbox` (`Projects\chromatin-studio` under Dropbox) does not exist, so `data_dir` and `documents_dir` do not either; none of the three is a required location.
- Which long run should use the cards first is the owner's choice (listed in `STATUS.md`). CUDA support is still not evidence of full-model GPU acceleration: the host CPU evaluates forces and reactions.

## Tutorial chapter 21 checked at 1× (2026-12-22)

- Checked from the committed video (`tutorial/chromatin-studio-tutorial.mp4`, frames at 790, 811 and 835 s) and its timed notes; nothing was re-rendered and no code changed.
- The on-screen notes are readable: 141, 122 and 188 characters shown for 22.0, 19.8 and 24.2 s (6.4, 6.2 and 7.8 characters per second; the median over all 67 notes is 6.9), in large type under the capture.
- The captures are the weak part. The interface occupies about 70% of the frame width, so its text is about 9 px tall at 1080p. The Learn-view capture in this chapter still reads "the 200 bp model stays the default", directly above a note that says the default is 1 kb.
- Next: retake the captures on the 1 kb default with a narrower window or browser zoom, starting with this Learn view (listed in `STATUS.md`).
- Also noted: branch `calib/more-combinations` is 6 commits ahead of `main` (2026-12-10 to 2026-12-18) and its contact, segment and reservoir calibration work has no entry in this file.

## Tutorial describes the 1 kb default (2026-12-10)

- The owner saw the website tutorial still say the 20 Mb presets use 10 kb beads and that 200 bp is the default. Chapters 01 and 21 (narration, captions, transcript) now name the default 1 kb model with five nucleosome sites per bead, say most chapters were recorded at 200 bp, and call 200 bp the calibration reference. The tutorial no longer mentions 10 kb.
- Learn view (Chromatin and Nuclear architecture notes) and the Chromatin builder help text updated the same way.
- Evidence: Kokoro af_heart narration regenerated for 01 (50.2 s, 152 wpm) and 21 (64.6 s, 151 wpm) on the owner's PC; full video re-rendered in the cloud (21 chapters, 1,069.4 s); `tests.test_tutorial_sync` and `tests.test_tutorial_server` pass. Captures were not retaken, so the screens still show the 200 bp recording models.
- The legacy `chromatin-studio-tutorial-2x.*` files (7 Nov, unused by the player) still mention 10 kb.

## 1 kb clock finished (2026-12-06, late)

- 70k-bead source geometry, two trajectories of 250,000 units at dt 0.004 (`analysis-70k/` in the 1kb-clock data folder). Length 21.2 nm (95% 20.6–21.8). Time 4.01 ms/unit on the fit half (seeds within 4%, log error 0.053); holdout half fails at that clock (0.42) because its MSD is 1.5x larger at every lag; alone it gives 1.92 ms (0.036). All acquisitions: 21.3 nm, 3.40 ms → `KB1_CLOCK` in `components/core.py` (needs review, range 1.9–4.0 ms). Figure `cal-1kb-clock.png` (`plot_70k_final.py`).
- Protein rates converted in the paper (HP1 7 s, Sox2 13.3/0.82 s, p300 26 s → 4.9e-4, 2.6e-4/4.1e-3, 1.3e-4 per unit); not applied to `coarse_1kb` yet.

## Bead-interior tables for every factor, held-out tests, method in the paper (2026-12-06, evening)

- `bead_rate_table` keyed by count classes of site kinds (vacant, unmodified, marks); `coarse_1kb` carries tables for the HP1-like reader, the Sox2-like TF and p300, literature affinities (Kilic 2015, Chen 2014, Li 2019, Soufi 2012, Ferrie 2023; assumed magnitudes marked in `species.py`), and an optional region `tf_release_multiplier` for specific sites.
- Reference runs per factor at h = 0.2, 0.8, 3.2 (`run_classes.py`, data `<runs_dir>/bead-interior/runs-2026-12-06b/`). Held-out (fit on half the arrangements, predict the other half): residence log RMSE 0.048/0.063/0.026 vs noise 0.077/0.066/0.033 (rule 0.35/0.39/0.16); arrival 0.14/0.12/0.04 vs noise 0.08/0.08/0.05. Two independent HP1 runs agree to 0.050. Factors depend on h (within 20% of 1 at 0.2, up to 3.5 at 3.2).
- Paper Section 11.6.1 rewritten as a step-by-step method with five new figures (`paper_figures.py`); PDF rebuilt.

## Bead-interior calibration and the 70k clock resume (2026-12-06)

- New `tools/calibration/bead-interior/`: a batched PyTorch copy of the engine's reader rules on a nucleosome chain (parity with the CPU engine within 3–9%), 243 site patterns per 1 kb bead, the Kilic 2015 12-nucleosome arrays, and four ways to set bead rates: count-class lookup, the engine's mean-field sum rule, a small neural surrogate, Markov lumping of a fitted rebinding kernel.
- Residence log-RMSE against the reference: lookup 0.050, lumping 0.051, surrogate 0.067 (cross-validated), mean-field 0.151. Count of marked sites dominates; arrangement moves residence about 6%. Mean-field misses unmodified arrival by about 2x.
- Spreading: within-bead contact probability is 0.99 for neighbours and falls to about 0.1 at 9 nucleosomes; the engine's flat 1/K weight spreads domains about 1.7x too slowly.
- In the engine: optional protein `bead_rate_table` (count-class capture and release factors, 1 at a fully marked bead) and mark `interior_spread_factor`; `coarse_1kb` uses the HP1 table and 1.72 for H3K9me3. Absent = unchanged; 6 new tests.
- Run data: `<runs_dir>/bead-interior/` (folder set in `local_paths.yaml`). Paper Section 11 has three new figures. The PDF was not rebuilt.
- 70k clock run: died twice (app update 2026-12-01, CUDA illegal address 2026-12-06 when another process shared the GPU). `run_70k.py --mode prodcont` resumes from the last frame; `analyze_70k.py --allow-partial` reads chained segments. Partial result: 20.97 nm per bead, 0.00376 s per unit, holdout fails.

## 1 kb focus: nucleosome sites inside 1 kb beads (2026-12-05)

**Why.** The owner annotated the software paper and decided to focus on the 1 kb coarse-grained model while still simulating nucleosomes, marks, TF binding, remodeling and transcription inside coarse beads, with accurate calibration. On a decision card the owner chose one codebase: 1 kb is the only scale for new work and for the paper; the 200 bp model stays only as the calibration reference for the rules inside 1 kb beads (not a separate project). 10 kb is no longer a focus.

**What changed (engine, schema, interface; optional; K = 1 replays exactly).**

- `chromatin.nucleosomes_per_bead` K (1–16): marks and nucleosome occupancy live on a site lattice of N·K sites. Per-site binding clocks (bond stores `site`), per-site release, writers on their site, recruited coactivator and anchored remodeler rates shared over the anchor bead's K sites, polymerase reads/evicts the site under it, sliding on the site lattice across bead boundaries, spreading in nucleosome equivalents, bead stiffness weighted by occupied fraction, promoter/tether mark gates use "any site". Rules listed in CONTRACT.md.
- `chromatin.state_interaction_combination` (`deepest` when absent, legacy; `sum`): wells add, and with K > 1 are weighted by marked fractions. Owner's note: "This force does not make sense if simply the larger energy is taken."
- Optional `proteins[].facilitated_dissociation` `{rate, radius, competitors}`: release + rate × nearby free competitor molecules (reads positions only).
- Preset `coarse_1kb` ("1 kb working model · 2 Mb"): Jusuf mechanics, K = 5, TF, p300 writer, HP1-like reader on an H3K9me3 domain, one gene with enhancer/promoter, nucleosomes, explicit transcription; illustrative rates. It is the app's startup model. Presets carry a `group` (main / reference); the picker shows 200 bp and 10 kb presets under "Calibration references".
- Software paper: Sections 0–4, 7, 8, 10–14 updated for the 1 kb focus and the owner's margin questions; new figures `fig-bead-interior`, `fig-protein-modes`; `fig-potentials` redrawn with 1 kb values; prior work with citations in Section 1.5; calibration route in Section 11.

**Evidence (cloud CPU, this session).** Python suite 296 passed, 13 skipped (platform/GPU); Node interface tests 10 of 10; new `tests/test_bead_interior.py` (8). Replay: snapshots of all 14 earlier presets after 3–40 steps are identical to `main` (positions, marks, occupancy, genome tracks, contact energy). Cost (`tools/bead_interior_cost.py`, 300 steps, one core): `coarse_1kb` 24.9 ms/step at K = 1, 27.5 at K = 5, 29.0 at K = 10; reactions 4.5 → 6.1 → 7.8 ms, motion about 21 ms unchanged. Sub-steps at step 0: 1 for every preset except `assembly` (2) and `phase_separation` (50). No scientific workload was run; `coarse_1kb` rates are placeholders.

**Not done.** The coarse-graining weights (per-site hazard at a 1 kb bead, attraction and spreading weights, remodeler sharing) are uncalibrated. The HP1α and Donovan studies have not been rerun at 1 kb. The NumPy engine only for the full chemistry; OpenMM native refuses marks as before. The tutorial still shows 200 bp presets. The 70k-bead source-geometry clock fit has not been started (owner's PC was not reachable from this session).

**Next concrete step.** Start the 70k-bead clock fit at dt 0.004 on the owner's GPU (owner's note: "We must finish this, do whatever is needed"). Then calibrate per-site binding for Sox2 in mouse ES cells (owner decision 2026-12-06: mESC Sox2 first, a human line later) against the 200 bp reference, and rerun the HP1α study at 1 kb with and without facilitated dissociation.

## Review for the owner, and an equal-volume rerun scale (2026-12-01)

**Why.** The owner asked for one review once the 1 kb clock fit and the 3D comparison (previous entry) were in.

**Assessment given (Claude doc).** Neither model is shown to be off. Length agrees: 21.2 nm locally against the source's 21 nm. Time is untested until the source-geometry fit. Cohesin residence (4.5 min implied against about 22 min by FRAP) is a range to sweep, not a test. Recommendation: 1 kb as the main scale for large regions, with 200 bp for nucleosome-level questions, to be confirmed by an equal-volume rerun. Main simulations should model a whole region in one sphere, because a short window in its own wall distorts structure beyond about 50 kb at either bead size.

**Source-geometry fit.** One 70,000-bead bare chain at density 0.3 (radius 38.2), with no periodic images. The owner rejected periodic boxes because images would let distant regions interact. It initializes in about 10 s and stays on the native GPU path (about 2,400 steps/s for two chains). dt 0.008 failed the 2-SE dt check (bond scale +0.05%, z 5.1), so two trajectories at dt 0.004 take 20–43 h. That awaits the owner's go-ahead. Scripts are in `tools/calibration/jusuf2026-clock/` (merged 2026-12-06).

**What changed.** Study `resolution_jusuf2026` has a new scale `matched_volume`. The 200 bp sphere gets the 1 kb sphere's physical volume (radius / `length_ratio_200bp`, 0.32 from ⟨R²(2 kb)⟩ of the standard run). Lengths are matched at 2 kb and the slope is fitted over 5–30 kb, with 16 lifetimes. The `standard` scale is unchanged, so its result stays attributable. The analysis takes the match separation and slope range from the scale and reports ⟨R²(s)⟩ in matched units. Docs: JUSUF2026.md, COMPONENT_STUDIES.md and paper Section 10.

**Checks run.** `tests/test_components.py` and `tests/test_schema.py`: 30 passed. A tiny `matched_volume` run went end to end (not evidence).

**Next concrete step.** With the owner's go-ahead: the 70k clock fit (GPU) and `resolution_jusuf2026 --scale matched_volume` (CPU, about 20 h) on Home_PC.

## 1 kb clock for the Jusuf preset, and the standard 3D resolution run (2026-11-30/12-01)

**Why.** The owner asked for this engine's physical clock for `jusuf2026_1kb`, fitted the way Jusuf et al. (2026) calibrated their model. The 21 nm monomer size was to be a prediction check.

**What ran (owner's PC, RTX 3090; frozen source `228a5ba`; run data in `<runs_dir>/1kb-clock` (key `clock_data` of `local_paths.yaml`), not in the repository).** Bare polymer (no extrusion, E-P or marks) on the native OpenMM CUDA engine. 4 replicas × 85 million steps (340,000 reduced units, dt 0.004, ~16,000 steps/s for the GPU in total). Dense 15 ms-frame segments, and a dt 0.002 continuation for a timestep check. Fit with `calibration.fit_time_mapping` to `fbn2-rad21-2h-fit-corrected`, 20–1,200 s, as for the 10 kb baseline. Details and tables in [JUSUF2026.md](JUSUF2026.md); compact report in `references/hansen/clock-1kb-jusuf2026/`.

**Result.**

- **47.1 nm per bead** (95%: 46.8–47.8) and **0.0755 s per reduced unit** (95%: 0.072–0.079 over replicas, 0.068–0.085 over blocks). Log RMSE 0.058; slope 0.48 against 0.54. `fitted` by the tool's thresholds. Windows from 20–600 s to 20–3,600 s give 0.082 to 0.069 s per unit. Holdout (no refit) is 30% low, about as far as the two Fbn2 subsets are from each other. dt 0.002 and 0.004 agree within 0.8% on local ⟨R²(s)⟩ and short-lag MSD.
- **The 21 nm check fails because of the box, not the chain.** In this one-unit preset the 515 kb pair fills the density-0.3 sphere (⟨R²⟩ 181 against a uniform-sphere 164 bond units²). The local chain does match the source: extrapolating ⟨R²(s)⟩/s at 20–50 kb without confinement gives **21.2 nm**, against their 21 nm.
- With this clock, single-bead MSD at 0.05–0.5 s is about 0.0043 t^0.74 µm², 0.09–0.19× the HeLa nucleosome curve the 200 bp clock was fitted to. The 1 kb and 200 bp clocks disagree while the 1 kb preset is box-limited.

**Standard 3D `resolution_jusuf2026` run (owner's PC, CPU, frozen source `71c042e`; 18 of 18 runs, about 5 h).** 2 of 3 checks pass: the lattice reproduces the source (0.0034) and 200 bp matches 1 kb (0.0037). The P(s) slope check fails (−0.68 against −0.10 at 10–100 kb). A diagnosis from the raw results, with the study file unchanged: the 200 bp window's confinement sphere is about 2.5× smaller in matched units, so its ⟨R²(s)⟩ saturates by 15–20 kb. Its slope stays about −0.1 at every cutoff, including one chosen so that P(10 kb) is equal in both models. E-P gains and the CTCF-pair differences are within 1–2 SEM (about 9 independent samples per case). CPU cost per extruder lifetime: 0.22 h at 1 kb, 1.18 h at 200 bp.

**Not done.** No clock accepted for any preset. Cohesin rates have not been converted to seconds. The study's 200 bp confinement has not been corrected.

**Next concrete step.** Fit the 1 kb mechanics in the source's own geometry (one 70,000-bead chain in the radius-38.2 sphere, no periodic images; scripts prepared, dt choice pending with the owner). Then decide whether the 1 kb preset's confinement should change, and give the 200 bp window of `resolution_jusuf2026` the same physical volume as the 1 kb window before rerunning it.

## Documentation and tutorial: the 1 kb Jusuf baseline (2026-11-30)

**Why.** The owner asked for the tutorial and documentation to cover everything discussed about the Jusuf et al. (2026) parameters.

**What changed (documentation and tutorial only; no engine, schema or study code).**

- README: a section "Three resolutions" (200 bp default, 1 kb Jusuf baseline, 10 kb landscapes), the baseline-versus-beyond distinction, the source calibration and the open residence-time point.
- Paper: Section 1 (presets and resolutions), Section 11 (the source calibration and the 1 kb clock refit), Section 13 (roadmap). PDF rebuilt.
- Learn view: the Nuclear architecture topic has a fourth card, "Polymer baseline", on what the Jusuf preset takes from the source and what this project adds.
- Tutorial: new chapter **21-jusuf-baseline**, "Compare bead sizes with a published loop-extrusion baseline", after calibration. Three real captures from an isolated cloud instance (preset run for 2,300 steps on the NumPy reference engine, Cohesin builder, Learn note; provenance in `tutorial/capture-provenance.json`). Chapter 01's narration now says one chapter departs from 200 bp. Narration for 01 and 21 was generated on the owner's Windows PC with the pinned Kokoro setup (af_heart, 152.7 and 149.7 words/min) in a separate clone; the other 19 were reused. Rendered in the cloud: 21 chapters, 1,065.6 s. The renderer now prefers Liberation Sans (metric-compatible with Arial) on Linux. Not yet watched at 1×.
- (auto) The Cohesin builder shows each barrier's capture probability (`stall_probability`, blank shown as 1). Interface only; no engine or schema change.

**Checks run.** Python suite: 283 passed, 13 skipped (platform/GPU). Node interface tests: 10 of 10 (first run with Node available). `tests.test_tutorial_sync`: 5 of 5. `render_tutorial.py --validate-only`: valid, 21 scenes, 56 captures. Paper rebuilt (no figure redrawn, no simulation).

**Positions recorded, as the owner stated them.**

- The Jusuf parameters are the polymer and loop-extrusion baseline only. This project goes beyond them with explicit TFs, coactivators, recruitment at enhancers and promoters, and transcription; more species and mechanisms are to come, and phase separation is a goal.
- The default model stays at 200 bp (one nucleosome per bead) until the 3D 1 kb versus 200 bp comparison is in. The 20 Mb presets stay at 10 kb.
- Cohesin residence: the source settings imply about 4.5 min away from CTCF against about 22 min measured for cohesin overall (Hansen et al. 2017). The owner expects real variation in residence time; this is an open point to review once the running fits finish, not a verdict on either value.

**In progress elsewhere (no results here).** The Fbn2 fit of the 1 kb preset (this engine's 1 kb clock) and the standard 3D `resolution_jusuf2026` run.

**Next concrete step.** When those two runs finish, review them with the owner (residence time included), then decide the default resolution and which mechanisms to add next.

## Jusuf 2026 parameters at 1 kb and a 1 kb versus 200 bp comparison (2026-11-30)

**Why.** The owner asked whether the main simulations should use the polymer parameters of Jusuf et al. (2026) at 1 kb per bead, and whether that tells us if the 200 bp (one nucleosome per bead) approach is a good one.

**What changed.**

- Preset `jusuf2026_1kb` and `schema.jusuf2026_config(start, end, bp_per_bead, mechanics)`: one 2 Mb unit of the Jusuf model (1 kb beads, bond/angle/soft-core forces, 14 CTCF sites with capture probabilities, 11 sticky E-P elements at 3 kT, 8 extruders per 2 Mb with 300 kb processivity). Every value is from the authors' code (`ahansenlab/AbsQuant_analysis_code`); the mapping, unit conversions and what was not transferred are in [JUSUF2026.md](JUSUF2026.md). The default model is unchanged: this preset is offered alongside the 200 bp presets, not instead of them, until the comparison is in.
- Engine and schema: optional `barriers[].stall_probability` (0–1, default 1). Below 1 a leg draws once on reaching the barrier and a captured leg stays until unloading, as in the source translocator. At 1 no random number is drawn, so existing models replay exactly (all engine tests pass unchanged). Tests: `tests/test_engine.py` (stall probability), `tests/test_schema.py` (preset transcription, range check).
- Component study `resolution_jusuf2026` (one new file).

**Evidence (cloud CPU, this session).**

- 1D lattice, three tandem units, 600 extruder lifetimes: CTCF looping probabilities match the source model's simulated ground truth to 0.004 (mean absolute difference over 13 pairs) at 1 kb, and 200 bp matches 1 kb to 0.004. Source-model reproduction, not experiment.
- 3D: smoke scale only (not evidence). CPU cost on the 200 kb window: the 200 bp model takes about 6.6 times the 1 kb model per extruder lifetime. The standard 3D run (window 700–900 kb, 3 replicas × 4 cases, 4 extruder lifetimes each) was started on the cloud machine; its result is not in yet.

**Not done.** No physical clock in this engine for the 1 kb model. The source's own calibration (21 nm per monomer, 48 µs per step, 550 bp/s per cohesin leg) was read from the Supplementary Information later the same day and is recorded in [JUSUF2026.md](JUSUF2026.md); it applies to their integrator, so the 1 kb clock must be refitted to the same Fbn2 data. The 3D comparison result and a decision on the default resolution are pending.

**Next concrete step.** Analyze the standard `resolution_jusuf2026` run, then decide with the owner whether 1 kb Jusuf mechanics become the default for large models.

## Project housekeeping (2026-11-27)

Added a one-page [STATUS.md](../STATUS.md), a parked-thoughts file [THOUGHTS.md](../THOUGHTS.md) with `tools/thoughts.py` and `tools/next_steps.py`, and an "Owner's standing preferences" section in [AGENTS.md](../AGENTS.md) (parked thoughts, at most two self-started follow-ups per session, commit and push without confirmation). Documentation only: no engine, schema, study, tutorial or paper content changed, and no tests or simulations were run for it. This file remains the detailed record.

## Intended scientific scope

Support reusable models across diverse loci, from a small nucleosome-unit region to a coarse 20 Mb domain. The intended system connects protein diffusion and multivalent binding, chromatin state and mechanics, enhancer/promoter regulation, cohesin, nuclear environments and stochastic transcription. Users should be able to inspect mechanisms, disable them for controlled comparisons, export reproducible cluster experiments and calibrate against matching experimental observables.

The user selected individual nascent transcripts and diffusing released RNA as the first RNA representation. RNA bead chains, residue-level IDRs and fully emergent nuclear bodies remain future extensions. The interface and tutorial are part of the scientific tool, not optional presentation work.

## Implemented capabilities and their boundaries

| Area | Current implementation | Boundary that matters |
| --- | --- | --- |
| Chromatin mechanics | Bead–spring polymer, bending stiffness, soft repulsion, state-selective attraction and adjustable soft confinement | Soft potentials do not guarantee preserved topology. Resolution and density require independent justification. |
| Proteins and assemblies | Many species, molecular diffusivities, finite valence, reversible chromatin and protein links, optional IDR domain chains | Larger assemblies can form; this does not establish a phase diagram or sequence-specific protein chemistry. |
| Marks and accessibility | Binary marks, writers/erasers, optional contact spreading, occupied/vacant nucleosome sites, occupancy-dependent persistence | No histone-copy identity, wrapped DNA, tails or explicit histone reservoir. |
| Remodelers | Directly anchored or TF-recruited eviction, reassembly and adjacent-site sliding | Sliding moves occupancy and marks, conserves nucleosome number and leaves genomic coordinates/protein anchors fixed. No ATP cycle. |
| Whole nucleus and tethers | Optional soft ellipsoidal envelope around the confined territory; genomic tethering elements (e.g. LADs) whose beads attach stochastically to an envelope or body-surface anchor and feel a harmonic spring; attach/detach hazards can depend on a mark and on nucleosome occupancy | Phenomenological anchors: no lamina meshwork, pores, membrane mechanics or anchor diffusion. NumPy engine only; the OpenMM backends refuse these models. |
| Regulatory elements | Enhancer/promoter regions, TF preferences, explicit coactivator recruitment and configured contact-dependent rate gains | Mechanisms and parameters are hypotheses. No DNA sequence search or universally fitted enhancer model. |
| Transcription | Stochastic promoter switching and initiation; optional individual polymerases, elongation, pausing, RNA release/processing/decay | Rates are frozen within each reaction interval. No polymerase traffic/exclusion, finite polymerase pool or RNA-chain forces. |
| Chromatin feedback | Occupancy and engaged transcription can alter local persistence; polymerases can affect occupancy | These are configurable phenomenological couplings. |
| Cohesin | Stochastic loop extrusion with directional barriers (optionally leaky, with a capture probability), collisions and unloading/reloading; reproduces the Jusuf 2026 model's CTCF looping probabilities in 1D | No independently parameterized loading rate or completed published contact-map reproduction. |
| Nuclear environments | Separately configurable speckle and nucleolar spatial affinity fields and transcription responses | Fixed imposed fields; no nucleolar subphases, rRNA biogenesis or self-assembled organelles. |
| Inspection | 3D view, live 1D binding/occupancy, full genomic tracks, interaction context, regulatory rate decomposition and individual RNA views | Read-only snapshots; free proteins retain 3D positions instead of invented genomic positions. |
| Studies | Independent control/ablation runs and reference calculations | Quantitative manuscript conclusions and full spatial matched-allele comparisons remain unfinished. |
| Cluster execution | Validated draft export, Slurm/job-array scripts, headless execution, streamed results and provenance | Fresh runs only; the app does not submit jobs or provide exact checkpoint continuation. |

Detailed definitions and coordinate conventions are in [CONTRACT.md](../CONTRACT.md) and [README.md](../README.md).

## Experiment-matched component studies and the Evidence view (2026-11-21/22)

**Why.** The user asked for charts in the interface of the tests that were actually run, for more tests, and for models built from experiments: nucleosome effects on transcription-factor binding kinetics (Donovan et al.) and histone-mark effects on reader binding. Each model is checked against the experiment before anything is combined.

**Engine and schema (optional; defaults and seed replay unchanged).**

- `chromatin.binding_capacity` (1–64, absent = unlimited) caps protein bonds per chromatin bead. It is checked only when a capture is accepted, so it adds no random draws; a cap no bead reaches reproduces the unlimited trajectory exactly. Tests: `tests/test_binding_capacity.py` (4).
- `proteins[].mark_off_rate_multiplier` makes release mark-dependent (smallest factor among a bead's listed marks; `unmodified` otherwise). Tests: `tests/test_mark_release.py` (5).

**New studies.**

- `nucleosome_tf_kinetics`: a chain with static nucleosomes at binding sites and one monovalent factor. For Reb1, Cbf1, Pho4 and Gal4 the measured nucleosome/reference association and dissociation ratios are inputs (input-matched); the test is the ensemble affinity ratio implied by simulated occupancy against the papers' independent titrations (prediction, factor-of-2 window). Two release rules per factor: occlusion only, or occlusion plus the measured release change.
- `hp1_mark_density`: a 12-nucleosome array with H3K9me3 at 0–100% and one tagged reader (Kilic et al. 2015). One association hazard is tuned to the 100%/mononucleosome residence ratio; residence and association at 25–75%, and residence with competing unlabelled HP1α, are predictions.

**Evidence view.** An Evidence tab (`static/evidence-view.js`, `.css`) draws every saved `report.json` under the folder given by `--evidence DIR` or `CHROMATIN_STUDIO_EVIDENCE`: overview tiles, figures from each study's own figure data (hover values, keyboard stepping, table view), and every check with its acceptance window, grouped by evidence level and tagged input-matched, tuned or prediction. It only reads files (`/api/evidence`, `/api/evidence/report`). Reports are now format 2 (`changed_since_run`, `analysis_source_sha256`, `report-history/`). The chart palette was checked with a color-vision validator against the chart surface: all eight hues pass against their neighbours, but only the first three pass every pair, so a figure may use at most three hues (`core.MAX_COLORED_GROUPS`, enforced in `tests/test_components.py`). Checked in the in-app browser at 1440×900 and 375×812 with no console errors. Tests: `tests/test_evidence.py` (6); `tests/test_evidence_ui.cjs` (10) passed in Chromium through a small shim but has **not** run under Node (not installed here).

**Results at standard scale** (NumPy engine, Windows, Python 3.12; run data under `component-studies/` in the folder named in `LOCAL_DATA.md`; each run used a frozen source copy and was re-analyzed on 2026-11-22 with the current code, so reports list `changed_since_run`).

| Study | Result | Evidence level |
| --- | --- | --- |
| `nucleosome_tf_kinetics` (24 runs, source `src-2026-11-21`) | 26 of 28 pass. All numerical checks pass (realized kinetic ratios; occupancy-derived affinity equals kon/koff ratio). Occlusion alone predicts nucleosome/DNA affinity ratios of 55.4 ± 1.1 for Reb1 (measured S½ ratio 0.47–0.65) and 259 ± 2 for Cbf1 (2.7–4.1): **both fail**. Adding the measured slower release gives 0.37 ± 0.03 and 3.2 ± 0.3: both pass. Pho4 (98 ± 2, measured > 40) and Gal4 (134 ± 4, measured 93–140) pass with occlusion alone. | numerical; experimental (kinetics input-matched, affinity a prediction) |
| `tf_binding` (Sox2; 12 runs, source `src-2026-11-15`, finished 2026-11-21) | 13 of 15 pass. The free interval scales as 1/hazard (9.9, 4.9, 2.5 s for 0.08, 0.165, 0.33); the measured 3.5 s lies between scan points, and the selected point 0.33 fails the interval (2.5 vs 3.3–3.7 s) and the contact count (82 vs 84–97) while its bound fraction passes (0.27 vs 0.235 ± 0.047). Interpolation suggests a hazard near 0.235 would meet all three. Diffusion 0.8 vs 5 barely changes the means but changes the shape: median/mean free interval 0.27 vs 0.56 at hazard 0.33 (rebinding clusters). | numerical; experimental (tuned + predictions) |
| `hp1_mark_density` | First run (2026-11-21) stopped after 10 of 108 jobs: the spatial escape criterion counted the mononucleosome's inert spacer beads, and the array's neighbourhood filled most of the confinement. Kept as `2026-11-21/hp1_mark_density-superseded` with a note. Redesigned: bonds separated by gaps shorter than `merge_gap` form one episode (as within one camera frame), arrival rates use search time at risk, rare-binding cases run longer, hazards 0.5–4. Rerun (108 runs, source `src-2026-11-22`, 65 min on 12 workers; source matches the analyzing code): **8 of 14 pass**. Both bond lifetimes pass (marked 2.02 ± 0.01 vs 2; unmodified 1.31 ± 0.03 vs 1.25). The hazard scan brackets the measured 100%/mononucleosome residence ratio of 1.92 (hazard 0.5 → 1.47, 1 → 2.21), so the tuned point 1 narrowly fails (2.21 ± 0.11 vs ≤ 2.20); interpolation suggests a hazard near 0.8. Predictions at that hazard: residence at 25% (1.08) and 50% (1.38), the unmodified array (0.48) and association at 25%, 50% and 0% pass; residence (1.64) and association (0.82) at 75% fail by about the same overshoot as the tuned point. Competing unlabelled HP1α fails at all three concentrations: residence falls only to 2.14, 1.84 and 1.50 versus measured windows ending at 1.86, 1.17 and 0.95. | numerical; experimental (one tuned, rest predictions) |
| `fbn2_cohesin` | Not run. The 2026-11-15 queue stopped before `tf_binding` finished (background runs end when the app closes), so it never started. | — |

**Interpretation.** Steric occlusion alone cannot explain why pioneer-like factors bind nucleosomal and naked sites with similar affinity; the model needs nucleosomes to slow their release, as the experiments report. Because both kinetic ratios are inputs, this shows consistency between the kinetic and titration measurements as realized by a 3D search with rebinding, not a mechanism for the slower release.

For HP1α, rebinding among neighbouring H3K9me3 nucleosomes, with mark-dependent release and one tuned association hazard, reproduces how residence and association grow with mark density up to 50%. It does not reproduce competition. In the model a competitor only takes away sites to rebind, which can at most bring residence down to the mononucleosome level (ratio 1). The measured residence falls below that level, and at hazard 0.5 the model still stays above the 250 and 1000 nM windows (1.43 and 1.05). So the hazard choice does not explain the miss; the data point to a mechanism the model lacks, such as facilitated dissociation or HP1α–HP1α interactions.

**Tutorial.** New chapter 18, "Check what the component tests actually showed", follows the study-results chapter. It shows the Evidence overview, the Donovan affinity figure with a hover tooltip and the experimental checks with their basis tags. The three captures are real states of an isolated instance reading the saved reports (provenance in `tutorial/capture-provenance.json`, `evidence_capture`). Narration was generated locally with Kokoro af_heart for this chapter only (50.1 s, 151 words per minute, not accelerated); the other chapters' audio was reused unchanged. The video was re-rendered: 18 chapters, 743 s. The manifests were rewritten to repo-relative paths. The video has not been watched at 1× by a person.

**Checks run this session.** Python suite (`python -m unittest discover -s tests`, Windows, Python 3.12, OpenMM installed): 286 tests run, 285 passed, 1 skipped (the symlink case). `tests/test_evidence_ui.cjs`: 10 of 10 in Chromium through a shim; the Node interface tests were **not run** (Node.js is not installed). Standard-scale runs as listed above; no GPU run.

**Next concrete step.** Add one HP1α hazard near 0.8 and a Sox2 hazard near 0.235 (a few runs each) to confirm the interpolations. Then test a facilitated-dissociation rule for HP1α competition as a separate, optional mechanism, and run `fbn2_cohesin` overnight. Run the Node interface tests on a machine with Node.

## Logic review and component studies (2026-11-15)

**Why.** The combined models could not be interpreted because no single mechanism had been compared with a reference on its own. This increment reviews the engine logic and adds studies that switch on one mechanism at a time. See [COMPONENT_STUDIES.md](COMPONENT_STUDIES.md) for the commands and the module contract.

**Logic review.**

- Read in full: `engine.py`, `transcription.py`, `neighbors.py`, `chromatin_contacts.py`, `nucleus.py`, `kinetics.py`, `batch.py` and the ablation rules in `studies.py`. Forces were checked against their energies term by term; reaction rules were checked against their stated two-state, Poisson and exponential-clock forms.
- **No defect was found in the engine's mechanics or reaction rules.** The standard-scale component studies below agree with closed-form results for nucleosome turnover, promoter switching, RNA statistics and cohesin stepping.
- Not reviewed line by line: `server.py`, `cluster.py`, `calibration.py`, the two OpenMM backends, most validation branches of `schema.py`, and the browser code. Their existing tests pass.
- Fixed: `tests/test_tutorial_server.py` created a symlink in `setUpClass`, so on Windows accounts without the symlink privilege all five tests in the class errored. The symlink case is now its own test and is skipped there; the other requests run.
- Model properties that the review surfaced (documented behavior, not defects, but they matter for the comparisons below):
  - `chromatin.persistence_length` is a bending modulus. On a discrete chain the realized persistence length is shorter: `-bond / ln(coth(k) - 1/k)` with `k = persistence_length / bond_length`.
  - A chromatin bead has no binding capacity limit (2026-11-21: the optional `chromatin.binding_capacity` now adds one; absent still means unlimited). Any number of molecules can bind one bead; only soft protein repulsion limits crowding. Bound fractions therefore do not saturate at a site count.
  - Barriers are impermeable and never release a stalled cohesin leg. Unloaded cohesin reloads at once, so the number of bound extruders is constant.
  - Under the provisional 10 kb mapping the schema's maximum protein diffusion (5 reduced) is about 0.05 µm²/s. Protein mobility in the coarse presets is therefore far below live-cell transcription-factor diffusion and is not on the polymer clock.

**New: `chromatin_studio/components/`.** Seven studies, one file each, with a shared runner and command line. Every check is labelled `numerical_check`, `analytical_reference` or `experimental_reference`. Tests: `tests/test_components.py` (9 tests: module contract, end-to-end runs of every study at tiny scale, resume, partial results, check rules, a wrong-physics rejection).

**Results at standard scale (NumPy engine, Windows, Python 3.12, 8 parallel processes).** Run data is local, not committed (`component-studies/2026-11-15/` under the folder named in `LOCAL_DATA.md`).

| Study | Result | Evidence level |
| --- | --- | --- |
| `nucleosome_turnover` | 5 of 5 pass. Occupied fraction follows the two-state relaxation within 0.4% at five times (8 replicas × 4,000 sites). | analytical |
| `telegraph_transcription` | 6 of 6 pass in both transcription modes. ON fraction 0.199 and 0.200 (expected 0.200); mean RNA 19.9 and 20.2 (20); Fano factor 6.84 ± 0.05 and 7.07 ± 0.05 (6.93). | analytical |
| `cohesin_extrusion` | 6 of 6 pass. Growth speed 0.010256 beads per time (expected 0.010254); residence 6,464 ± 69 (6,436); loop at unloading 65.3 ± 0.6 beads (67, biased low by excluding chain-end residences); no leg crossed a blocking barrier. In physical units 0.500 kb/s and 22.1 min, which are **input-matched** and confirm unit conversion only. | numerical, analytical, experimental (input-matched) |
| `protein_diffusion` | 6 of 6 pass for single beads and 4-bead IDR chains. Centre-of-mass MSD is 0.0–1.5% below 6Dt, growing with lag (4.75 and 4.73 against 4.80 at t = 1.6); the shortfall is larger than the standard error, so it is a small real effect, probably soft collisions and the wall, and is not yet explained. | analytical |
| `polymer_wlc` | 4 of 4 pass (8 replicas × 6,000,000 steps, 48 beads of 25 bp). Neighbor-bond cosine 0.8272 ± 0.0008 against the exact 0.8300 (0.3% low, more than the standard error; soft bonds are the likely cause). Persistence length from tangent decay 47.2 ± 1.7 nm: consistent with the discrete-chain prediction of 45.6 nm and inside the 45–53 nm range for DNA, but **too noisy to tell 45.6 nm from 50 nm**. Mean-square end-to-end distance 500 ± 31 against 472. A modulus of 6.40 bonds instead of 5.88 would realize 50 nm at this resolution. The run's own report step did not write its log; the report was produced afterwards with `analyze`. | analytical, experimental |
| `tf_binding` | Running (6 cases × 2 replicas × 2,000,000 steps, started 2026-11-15 17:45 local); not yet analyzed. Analyzed 2026-11-22: see above. | numerical, experimental |
| `fbn2_cohesin` | Queued behind `tf_binding` (3 cases × 3 replicas × 6,000,000 steps, warm-started from the equilibrated Fbn2 baseline replicas; about 8 h); not yet analyzed. | experimental |

**How to read the experimental comparisons.** `tf_binding` takes the two Sox2 dwell times as inputs and scans the association hazard; the free interval is the tuning target, and the trial count and bound fraction are the tests. `fbn2_cohesin` fits nothing: it uses the literature cohesin count, residence and speed, and its headline checks are ratios of mean-square anchor separation between cases, which do not depend on the length mapping. Both use the provisional clock (`needs_review`) wherever seconds appear. Neither is a calibration.

**Tutorial.** No narration, capture or video changed: the component studies have no interface yet, and no engine behavior shown in the tutorial changed. The tutorial is now checked chapter by chapter by `tests/test_tutorial_sync.py` (5 tests: unique scene ids, transcript equals storyboard narration, every capture exists, caption and keyframe timings fill each chapter, recorded narration matches the current text). All five pass, so the existing 17 chapters are internally consistent. The video has still not been watched at 1×.

**Checks run this session.** Python suite: 270 tests run, 269 passed, 1 skipped (the symlink case), including the OpenMM tests on this machine. `chromatin_studio.validation --platform numpy`: 27 of 27 checks passed. The Node interface tests were **not run** (Node.js is not installed on this machine); no browser file changed.

**Next concrete step.** Run `python -m chromatin_studio.components analyze <dir>` on `tf_binding` and `fbn2_cohesin` when they finish and record the outcome here. If the wild-type anchor separation or looped fraction disagrees with the Fbn2 data, the first candidates are barrier permeability and CTCF occupancy, which the engine does not represent. A tutorial chapter for component studies needs an interface view first.

## Tutorial brought up to date: 20 chapters (2026-11-25)

The user asked for the tutorial to cover everything currently in the software, walked through clearly, because they use it to see what has been built.

- **New chapter 20-files-and-engines** (third in order): Import/Export of model files, Save run (applied model, current state and recorded history: one snapshot, not a trajectory), the Engine menu (Brownian reference; Polychrom/OpenMM computes forces and reactions on the CPU) and advisory size limits, shown by applying a 5,000-bead model and opening the Large model note.
- **New chapter 19-phase-separation** (after architecture): the Phase separation · 80 kb preset, attraction mode as shown in the builder, and the threshold. States were advanced with `NativePolymerSimulation` on the **OpenMM CPU platform** (GPU left to the clock runs; seed 42, 9 substeps) and loaded into an isolated workbench only for display; the narration says so. Logs: `tutorial/recording-phase-run-600.json`, `-1000.json`.
- **Finding, single seed.** At the preset's 600 scaffolds (0.083 per unit volume), no droplet held over 400,000 steps: the largest cluster (link 0.8) ranged 6–44 molecules and dissolved again. The earlier CUDA check at the same settings found one droplet of ~150–240, so the preset sits close to the threshold and nucleation there is stochastic. With 1,000 scaffolds, droplets of ~240–276 formed by 75,000 steps and persisted to 300,000 with 73–83% of members kept per 25,000 steps; several droplets (~250, ~250, ~150, ~70) had not merged. Few clients (3–9) sat in the largest droplet.
- **Interface gap the chapter works around.** The Interactions builder has no mode field: an attraction pair shows Link strength (well depth), Encounter radius (well range) and unused rate fields, and the note beside the matrix describes bonds only. Largest assembly counts bonds, so it reads 1 in attraction models. The attraction-mode validation note appears only after Apply, not on reload.
- **Edited chapters.** 01 (default model and small presets are 200 bp; only 20 Mb presets are 10 kb), 05 (bond mode versus attraction mode), 12 (exported jobs run only the integrator on the GPU; the native engine is used from Python and is not in the export), 18 (points to the software paper).
- **Not covered.** The 200 bp time-scale fit and nucleosome attraction (in progress on another branch).
- **Checks run.** `tests.test_tutorial_sync`: 5 of 5. Narration regenerated for 01, 05, 12, 18, 19, 20 (Kokoro af_heart, ~150 wpm); full video re-rendered. The software paper's interface section was edited (chapter count and length) but the PDF was **not rebuilt**: pandoc and Playwright are not installed on this machine. Not yet reviewed at 1×.

## Coarse phase separation on the GPU and advisory size limits (2026-11-25)

The user asked to remove the particle cap for the simulation, to have GPU phase separation built in, and for a coarse (one bead per protein) condensate model.

- **Attraction mode.** `interactions[].mode` is `bonds` (default, unchanged) or `attraction`: a flat-bottomed well between sticker beads, depth `strength` kT at contact (`sigma = r_a + r_b`), smoothly zero at `radius`, no force inside contact, plus a WCA core `4((w/r)^12-(w/r)^6)+1` (w = sigma/2^(1/6), r floored at sigma/2) for attracting pairs. Without the core, many attracting beads collapsed through the bounded soft repulsion (cluster densities 20–300 per unit volume, far above packing); a first version whose well kept pulling inside contact did the same. Attraction pairs take no `on_rate`/`off_rate` and form no bonds. Code: `Simulation._build_attraction` / `_attraction_terms` (`engine.py`), the matching `CustomNonbondedForce` in `openmm_native.py`, validation in `schema.py`.
- **GPU scope.** The native engine now accepts one-bead proteins whose only activity is attraction mode (no chromatin binding, writers/erasers, bond-mode interactions, bodies, genes, cohesin). Its static substep count assumes up to 12 close contacts; the first 500 steps use the reference engine's contact-based count, because initial placement allows overlaps down to 0.65 sigma. Without the sigma/2 floor, a 3 kT run blew up in mixed precision (stable in double precision); with it, 100k steps were stable. One earlier CUDA_ERROR_ILLEGAL_ADDRESS may instead have come from sibling GPU jobs being stopped (see the 200 bp clock notes).
- **Preset.** `phase_separation`: 400 × 200 bp chain, 600 one-bead scaffolds (scaffold–scaffold 1.5 kT) and 150 clients (client–scaffold 0.9 kT), radius 0.3, well radius 1.0, confinement 12.
- **Droplet checks** (CUDA mixed, `scratchpad` script, 300–500k steps, last half sampled every 20k; cluster link 0.8). Depth scan at 600 scaffolds: 1.0 kT none; **1.5 kT one droplet** (~150–240 molecules, density ~4 vs packing ~6.5, ~13% of members replaced per 20k steps); 2.0 kT two unmerged droplets with little exchange; 3.0 kT several small arrested clusters. Concentration scan at 1.5 kT (scaffold number density): 0.014, 0.034 and 0.055 no droplet; 0.083 one droplet with dilute 0.050; 0.138 two droplets with dilute 0.038. So a threshold lies between 0.055 and 0.083, and the dilute concentration does not rise with total amount, as coexistence requires; exchange continues. Runs were not long enough for droplets to merge at 0.138, and 0.055 (above the measured dilute level) may be metastable. These are single seeds.
- **Caps are warnings.** Chromatin beads (4,000), particles (6,000), cohesins (256), protein count per species (500), species (32 → 1,024) and marks (16 → 256) no longer stop a model; beyond the old sizes validation warns. Genes, regulatory regions and transcript caps are unchanged.
- **Timings** (`chromatin` env, RTX 3090; the GPU was shared with four 200 bp clock replicas, so GPU figures are pessimistic). CPU engine, Nuclear model scaled with full chemistry: 480 beads 3 ms/step; 5k 19; 10k 35; 20k 98; 50k 220 ms/step. Frame JSON 0.07 → 6.8 MB and 0.03 → 0.23 s to build. GPU native, bare polymer: 5k–50k beads 0.4–0.7 ms/step. GPU droplet models (9 substeps): 10k beads + 5k/10k/20k scaffolds 9–11 ms/step; 50k beads + 20k scaffolds 16 ms/step. Frames for those are 4–17 MB, which is why the viewer must send a thinned selection.
- **Checks run.** Python suite: 297 passed, 1 skipped. New `tests/test_attraction.py` (schema, energy gradient, well values, core, no bonds, native scope, Reference parity 1e-12 and CUDA parity 1e-4). Node interface tests not run (Node.js not installed); the only browser change is the limits note text.
- **Next.** Viewer thinning (send a chosen fraction per species and of the chromatin), then longer and replicated droplet runs, chromatin–protein attraction, and patchy valence if needed.

## Provisional 200 bp nucleosome-unit clock (2026-11-25/26), status `needs_review`

The user asked where the polymer parameters came from, and for a 200 bp length and time scale. **Origin:** bond 0.85, `bond_k` 45, bending modulus 2, repulsion 8, bead diffusion 0.08 and dt 0.002 were reduced-unit defaults already in `schema.py` at the first upload (2026-11-06), with no recorded source. The calibration protocol froze them and fitted only the unit mapping. The 10 kb clock (47 nm, 0.2 s) is that mapping.

**Plan agreed with the user.** Length comes from geometry, compaction from the measured nucleosome constraint radius, and stiffness is bracketed. Time is fitted last, to live-cell nucleosome motion. Inputs, quotes and assumptions are in [`references/nucleosome_msd/reference.json`](../references/nucleosome_msd/reference.json). No data files were downloaded.

- **Length (geometric):** the engine's excluded-volume diameter equals the rest bond (0.85). One bead diameter is one 11 nm nucleosome core (Luger 1997), so the mapping is **12.94 nm per unit**. A 20 nm per unit sensitivity case assumes a stretched ~50 bp linker.
- **Domain size and density:** 2,000 beads (400 kb) in a soft wall of radius 10.2 units (132 nm). That is the constraint radius of Iida et al. 2022 as corrected in 2025. It implies 0.34 mM nucleosomes, inside the literature range of 0.13–0.5 mM (an estimate plus ChromEMT). **[Assumption]** The domain is 2,000 nucleosomes.
- **Time target:** HeLa interior single-nucleosome MSD 0.018 t^0.44 µm², 0.05–0.5 s (Shinkai et al. 2016, 3D as published). The simulation is forward-modelled through the camera: 50 ms exposure blur (**[Assumption]** exposure equals the frame interval) plus 15.55 nm localization noise per axis. Held out: Nagashima 2019 (RPE-1, 0.018 t^0.28) and the Iida 2022 exponent (0.45).
- **Runs:** native CUDA (RTX 3090, mixed precision), dt 0.002. Four stiff replicas (`persistence_length` 2) and two flexible (0) replicas, each 20,000 units of equilibration plus 80,000 recorded units. Three stiff replicas first died together on a device-wide `CUDA_ERROR_ILLEGAL_ADDRESS` and were rerun from scratch. Run data: `chromatin-runs/clock-200bp/` (see `LOCAL_DATA.md`).
- **Stationarity:** interior R²(50 beads) falls about 10% during the first quarter of the record (equilibration frames) and is flat afterwards. The 50 ms MSD differs by 0.05–3% between the first and second halves of each recorded window.

**Result (stiff chain, 12.94 nm): 1.34×10⁻⁵ s per unit** (replica bootstrap 0.95–1.78×10⁻⁵; the 81-point search grid has 6% steps). That is about 3.7×10⁷ steps per second of real time at dt 0.002. Log RMSE 0.049; MSD slope 0.48 (simulation) against 0.44 (experiment); the optimum is not at a search boundary. Implied short-time nucleosome mobility: 0.08 × 12.94² nm² / 13.4 µs ≈ 1.0 µm²/s.

| Variant | s per unit | log RMSE | slope (exp. 0.44) |
| --- | --- | --- | --- |
| Primary (blur + noise) | 1.34e-5 | 0.049 | 0.48 |
| No noise offset | 8.9e-6 (search edge) | 0.147 | 0.55 |
| No motion blur | 3.6e-5 | 0.055 | 0.36 |
| Noise offset × 1.5 | 1.9e-5 | 0.024 | 0.44 |
| 20 nm per unit | 1.3e-4 | 0.111 | 0.59 |
| Flexible chain (persistence 0) | 1.0e-5 | 0.277 | 0.39 |

- **The camera model dominates the uncertainty**, as it did at 10 kb: blur and noise assumptions move the clock over 0.9–3.6×10⁻⁵ s. An independent exposure time and noise estimate for the Maeshima-lab data would constrain it best.
- **Stiffness bracket:** the flexible chain cannot reproduce the curve shape (RMSE 0.28), so `persistence_length` 2 is retained.
- **Holdouts:** RPE-1 (Nagashima): the model is 0.84× the observation (log RMSE 0.28), with slope 0.48 against 0.28. That is a different cell line with a much flatter curve. The Iida HeLa exponent of 0.45 is consistent with 0.48.
- **Statics (prediction, not fitted):** RMS distance at 1, 2, 5 and 10 kb is 41, 64, 98 and 123 nm, saturating at about 140 nm beyond 20 kb because of the domain wall.
- **The 200 bp and 10 kb clocks disagree.** Over 0.05–0.5 s, a 10 kb block (50 beads) of the 200 bp model has a centre-of-mass MSD of 0.0023–0.0087 µm². A bead of the Fbn2-fitted 10 kb model, simulated from its equilibrated replicas, has 0.0002–0.0010 µm² (`clock-200bp/clock-consistency.json`). That is 8–11× lower. Its implied bead friction is about 30× higher than a Rouse coarse-graining of the nucleosome model would give. The 10 kb model is therefore valid only on its own fitted, minutes-scale window. Switching scales needs a coarse model refitted to both the short-lag block motion of this reference and the Fbn2 curves. The new attraction term is a candidate for the long-time slowing. See [MULTISCALE_DESIGN.md](MULTISCALE_DESIGN.md).
- **Timestep:** From an equilibrated state, dt 0.001 (one replica, 10,000 units) against the dt 0.002 production record (4 replicas). Single-bead MSD at lags of 5, 20, 100, 500 and 2,000 units differs by −0.6%, −0.6%, −1.6%, −4.1% and −1.4%, and mean-square bond length by +0.2%. That is consistent with replica noise, but only one dt 0.001 replica finished. The other dt-check runs died on the same device-wide `CUDA_ERROR_ILLEGAL_ADDRESS` when sibling processes on the GPU were stopped (`clock-200bp/dtcheck-report.json`). The fitted lags (3,700–37,000 units) were not checked directly at dt 0.001.

**New optional mechanism.** `chromatin.self_attraction` `{strength, range}` is a uniform nucleosome–nucleosome well, implemented in both engines. Reference-platform forces and energies are exact to 1e-12, and the CUDA force error is about 1e-6 relative. It is absent by default, so earlier trajectories are unchanged. It was **not** fitted: constraining it needs distance-vs-separation data (for example Bintu 2018 traces). The text of the tracing papers gives no such numbers, and downloading the data needs the user's approval.

**Studies moved to the 200 bp clock.** `cohesin_extrusion` now runs on 4,000 beads of 200 bp (800 kb) with rates set from 0.5 kb/s and 22 min through `NUCLEOSOME_CLOCK`. The step rate per leg is 50× larger per second, in beads, than at 10 kb. Rerun (standard, 8 replicas × 1,000 residences, 2026-11-26): **5 of 5 pass**. Speed 0.49994 kb/s and residence 22.0 min are input-matched. There were no barrier violations. Processivity is reported as not testable at this size, because the expected 660 kb loop is close to the chain length. `protein_diffusion` now uses 200 bp labelling and the 200 bp conversion: **6 of 6 pass**, unchanged. One reduced diffusion unit is about 12.5 µm²/s, so free TFs at 1–10 µm²/s correspond to 0.08–0.8 reduced, unlike on the 10 kb clock. Both were collected into the software paper.

**Not feasible at 200 bp.** `tf_binding` (Sox2) needs minutes of real time per run: 3.5 s free intervals, 13 s dwells, about 100 trials. That is about 10⁹–10¹⁰ steps with proteins on the host engine. It stays on the 10 kb clock. Hours of biological time need coarse beads with an explicit nucleosome lattice ([design sketch](MULTISCALE_DESIGN.md), the user's proposal).

**Checks run.** Python suite: 290 passed, 1 skipped, including the new `tests/test_self_attraction.py` (4) and a Reference-platform native parity test for the attraction. `chromatin_studio.validation --platform numpy`: 27 of 27. Node interface tests were not run (Node.js is not installed); no browser file changed. The software paper sections (02, 03, 05, 11, summary), data and figure `cal-200bp` were updated. The PDF was **not rebuilt**, because pandoc and Playwright are not installed on this machine.

**Next concrete step.** Refit the 1 kb or 10 kb coarse model against this reference (block MSD and statics) and Fbn2 together, then implement the sub-bead lattice.

## Small presets at one nucleosome unit per bead (2026-11-25)

The user asked for one nucleosome per bead in every model that can carry it.

- **Default model and four presets.** `default_config()` is now 96 kb as 480 × 200 bp `nucleosome_unit` beads (was 96 × 1 kb). Marks, barriers and the gene keep their genomic layout (1 kb bead *i* became beads 5*i*…5*i*+4); confinement radius 11 → 14. Nuclear neighborhood, Reader–writer memory and Loop extrusion inherit it; Multivalent assembly is 64 kb as 320 beads in radius 9 (was 64 beads in radius 7). Per-bead mechanics and rates (bond, stiffness, diffusion, cohesin step, elongation, spreading) were **not** rescaled, following the existing 80 kb nucleosome-unit preset; they remain illustrative. `examples/` for these presets were regenerated.
- **20 Mb presets stay at 10 kb** and `twenty_mb` now states `representation: coarse` explicitly. One nucleosome per bead at 20 Mb needs 100,000 beads, above `MAX_CHROMATIN_BEADS` (4,000) and `MAX_PARTICLES` (6,000).
- **Component studies.** `bare_config` no longer inherits the nucleosome-unit label. Nucleosome turnover, nucleosome–TF kinetics (200 bp) and HP1 mark density (177 bp) were already one nucleosome per bead; the worm-like-chain study stays at 25 bp because it tests bare DNA. Telegraph transcription now inherits 200 bp (its observables do not use bead size). Protein diffusion is pinned to its earlier 1 kb label, and TF search (10 kb) and cohesin extrusion (10 kb) are unchanged: all three convert units with the provisional 10 kb clock, and no 200 bp clock exists. Moving them needs that clock first (pending the user's decision).
- **Seed replay.** Saved runs of the four old presets no longer match the presets of the same name.
- **Checks run.** Python suite: 285 passed, 1 skipped (one calibration test hard-coded 1,000 bp and now uses 200). `chromatin_studio.validation --platform numpy`: 27 of 27. Node interface tests not run (Node.js not installed).

## Tutorial at 200 bp per bead throughout (2026-11-24)

The user's review notes asked three things: why the tutorial does not use the 200 bp setting, what "25.6 kb nucleosome access" means and what "release hazards" are, and why the nucleolus sits at the side of the nucleus.

- **200 bp everywhere.** Chapter 01 now opens on the 80 kb manuscript-hypothesis model (400 × 200 bp) instead of the 20 Mb preset at 10 kb per bead; the 10 kb presets are only mentioned. Chapter 17 now uses the 80 kb model too. Chapters 02 and 04 were reworded so the 80 kb model is the main example, and the sentence comparing 200 bp sites with 10 kb bins was removed from chapter 03.
- **Plain-language terms.** Chapter 03 now says the 25.6 kb example is a 25.6 kb stretch (128 × 200 bp beads) set up to show how nucleosomes control which sites proteins reach, and defines the association hazard (how often a nearby molecule binds, per unit time) and the release hazard (how often a bound molecule lets go; its inverse is the mean bound time). Chapter 16 describes the occupied/vacant multipliers the same way.
- **Nucleolus faces the interior.** `static/app.js` (Bodies → Add Whole nucleus): the default envelope used to be centred at (−4.2R, 0, 0), which put the territory's +x side, where every preset places the nucleolus, against the periphery. It is now centred 4.2R from the origin in the direction of the first enabled nucleolus (x–y plane), so the territory meets the envelope on the side away from the nucleolus. Without a nucleolus the old placement is kept. This changes only newly added envelopes; saved configurations and engine behaviour are unchanged, and seed replay is unaffected. The editor note says so.
- **Captures.** Nine captures were retaken from isolated servers with headless Chrome and real UI clicks (`capture-provenance.json`, `bp200_capture`): chapter 01 (two), chapter 17 (four: the 80 kb model plus the app's default envelope, which was checked against the UI draft, and one accelerated LAD tether over the H3K9me3 domain, 10 of 50 beads attached at reduced time 6.0) and chapter 18 (three; two are byte-identical to the previous ones). The old 17 and 18 provenance records are kept and marked superseded. The capture script is kept with the run data, not in the repository.
- **Narration and video.** Kokoro af_heart narration was regenerated for 01, 02, 03, 16, 17 and 04 (150–154 words per minute, not accelerated); the other 12 were reused. Re-rendered: 18 chapters, 787.7 s (`--validate-only`: valid, 45 captures). Manifests were rewritten to repo-relative paths. The legacy `chromatin-studio-tutorial-2x.*` files (7 Nov) are out of date and lack chapters 17–18; the player does not use them.
- **Checks run.** Python suite in the `simlive` environment with its DLL path set: 277 run, 1 skipped, and `test_tutorial_renderer` could not import (that environment lacks imageio-ffmpeg); in the render environment its 10 tests pass, so 286 tests, 285 pass, 1 skipped. Without the conda DLL path, NumPy's `eigvalsh` crashes the process (0xc06d007f), which is an environment issue. Node interface tests were **not run** (Node.js is not installed), so the `app.js` change is covered only by the UI draft check above. The video has not been watched at 1×.
- **Next concrete step.** Watch the tutorial at 1×; decide whether to rebuild or delete the 2× files.

## Tutorial scale-wording revision (2026-11-12)

A viewer read "each bead is 10 kb" as contradicting "bead = nucleosome". Both are valid: bead size is a setting (`bp_per_bead`); the 20 Mb overview uses 10 kb bins, and the detailed 80 kb and 25.6 kb examples use 200 bp coarse nucleosome units. The tutorial opened with the 10 kb example without saying so.

- Rewrote chapters 01 and 02 (narration, transcript and captions) to state bead size as a setting and to tie 200 bp to one coarse nucleosome unit.
- Chapter 12 now says only bare-polymer models run fully on the GPU (native backend); models with proteins still evaluate forces and reactions on the CPU.
- Audited the other chapters against the contract and status; no other scale or limit claims needed changes.
- Added a future-update checklist to [tutorial/README.md](../tutorial/README.md).
- **Regenerated later the same day:** installed Python 3.12 and Kokoro on the Windows machine (venvs outside the repo), narrated scenes `01-overview`, `02-build-and-learn`, `12-cluster` and `17-nucleus-tethers` (the other 13 reused), and rendered all 17 chapters (691.8 s, natural 1× pace). The old video lacked chapter 17.
- `render_tutorial.py` gained a Windows Arial fallback. On Windows run with `PYTHONUTF8=1`, or the renderer fails on the "≈" in a caption. The renderer wrote absolute local paths into `render-manifest.json` and `render-timeline.json`; they were rewritten to repo-relative `narration-neural/...` before committing.
- **Not done:** captures were not retaken (chapter 01 still shows the 20 Mb capture, which matches the narration). The video was rendered but not watched at 1×, so audio, key-point readability and transitions are unreviewed.
- Next concrete step: watch the video at 1× and fix any problems.

## Latest completed increment

**Whole nucleus, tethering elements and occupancy views (2026-11-09, uncommitted on `feat/nucleus-tethering`).**

- [`nucleus.py`](../chromatin_studio/nucleus.py): soft ellipsoidal envelope `U = k/2 |u|²(1 − 1/ρ)²` outside the envelope, with an exact gradient. For a sphere it reduces to the confinement-wall law. RNA points also feel the envelope.
- Tethering elements (`nucleus.tethers`, up to 128): genomic intervals whose beads attach one at a time, with these rules:
  - **Anchor:** the radially projected point on the envelope, or on an enabled body surface.
  - **Attach:** a bead attaches when it is within `capture_distance`. The hazard is `attach_rate × occupancy_attach_multiplier[state]`, gated by an optional `required_mark`.
  - **Detach:** the hazard is `detach_rate × occupancy_detach_multiplier[state]`.
  - **Events:** each transition emits `tether_attach` or `tether_detach`.
  - **Replay:** a model without a nucleus draws no extra random numbers, so legacy seeds replay unchanged.
- Release multipliers may now reach 1000. Occupied-site release can therefore follow measured nucleosome-induced dissociation ([Luo et al. 2014](https://doi.org/10.1093/nar/gkt1319); [Donovan et al. 2019](https://doi.org/10.15252/embj.2018100809)).
- Study conditions `no_tethering` and `no_nucleus` were added.
- Interface changes:
  - **3D view:** envelope rings, a **Whole nucleus** framing toggle, amber tether links with anchor markers, and hollow vacant-nucleosome beads (**Occupancy** toggle).
  - **1D Live binding:** Cohesin, mark and **Tethers** rows (element intervals, attached beads, attach/detach glyphs). The Nucleosomes row now keeps every vacant site visible at any zoom, with an occupied-fraction count.
  - **Bodies editor:** a **Whole nucleus & tethering** section for these settings.
- The tutorial gained chapter 17, "Add the whole nucleus and tethering elements". It uses four captures of real states from an isolated UI-check instance with accelerated tethers. The storyboard validates in captions-only mode (17 scenes, 760 s). Narration and the rendered video were not regenerated, because the Kokoro voice model is not installed on this machine.
- Evidence: 11 new tests in [`tests/test_nucleus.py`](../tests/test_nucleus.py) cover the sphere law, the ellipsoid gradient, force/energy consistency, events, the read-only snapshot, the capture range, occupancy/mark hazards, legacy replay, ablations, native refusal and the schema. Full suite: 250 passed. The 5 `test_tutorial_server.py` tests were deselected because they need the Windows symlink privilege (WinError 1314), which is unrelated to this change.

**Should the polymer have constraint forces?** Not as rigid bonds. In the equilibrated Fbn2 baseline the bond length is 0.90 ± 0.15 units (16%). Only 0.5% of bonds exceed 1.5× rest length, and no bead pair overlaps deeply. Holonomic constraints would therefore change little, and they would alter the dynamics the clock was fitted to. At 10 kb per bead, the bead is a fluctuating blob, so a fixed length is not physically motivated. The soft repulsion (barrier about 4 kT) does allow occasional chain crossing. Stronger excluded volume is the option to consider only if topology or entanglement matters to a question.

The v0.10 increment is complete:

- **1D genome → Live binding → Binding detail** displays actual direct-bound molecules and occupied/vacant sites at suitable resolution. A selected site exposes association and release hazards for each species.
- Each protein has independent occupied/vacant factors for capture and chromatin-bond release. Gaps need not favor every species; mark-dependent readers can lose binding opportunities.
- The **Live nucleosome access · 25.6 kb** preset uses 128 × 200 bp sites with initial gaps, distinct TF/reader preferences and an explicit remodeler.
- Remodelers can evict, reassemble and slide occupancy. Eviction clears marks; reassembly begins unmarked; sliding carries marks to an adjacent vacant site.
- Structured genomic events include binding, release, sliding and occupancy observations. The engine retains up to 2,048 events; the browser caches up to 240 and displays a recent filtered subset. Turnover observations resolve reaction-interval endpoints; event IDs follow emission order across operator-split updates.
- Study ablations neutralize both occupancy-sensitive capture and release, and disable sliding when turnover is disabled.
- The tutorial was rebuilt with 16 chapters, close-up views, natural-paced narration and current event provenance. It is a scripted walkthrough of genuine captured states, not continuous simulation footage.

## Evidence from the latest completed checks

These are recorded results from the feature implementation, not a claim that every new checkout or future edit has already passed them. Compare report hashes with the source before reusing results.

| Evidence | Recorded result | Scope and location |
| --- | --- | --- |
| Python suite | 237 tests run: 235 passed, 2 skipped | CUDA/OpenCL hardware checks skipped. [v0.10 report](../benchmarks/nucleosome-access-v0.10.json) |
| Interface helpers | 75 tests passed | Node tests; distinct from visual browser inspection. Same [report](../benchmarks/nucleosome-access-v0.10.json). |
| OpenMM Reference smoke run | 200 steps; 11 checks passed; 8 bindings and 2 releases | CPU execution with finite coordinates/rates. No sliding occurred in this short run. Same [report](../benchmarks/nucleosome-access-v0.10.json). |
| Recorded live example | 4,900 NumPy steps; 171 bindings, 146 releases, 21 slides, 15 evictions, 7 reassemblies | Occupancy balances as 117 − 15 + 7 = 109; vacant sites are unmarked. Same [report](../benchmarks/nucleosome-access-v0.10.json). |
| Analytical polymer fixture | 14 of 14 saved checks passed | Gaussian-chain/loop reference fixture; not a production-model biological fit. [Reference results](../benchmarks/reference-results.json) |
| Study reference controls | 9 of 9 saved checks passed | Limited stochastic controls, not full manuscript reproduction. [Verification](../references/manuscript/verification.json) |
| Tutorial | 610.4 seconds; 18,312 decoded frames; 16 chapters; audio in every chapter | [Media validation](../tutorial/render-validation.json) and [source validation](../tutorial/render-source-validation.json). No human listening review is claimed. |

## Physical calibration is unfinished

Completed: MSD import/analysis/fitting tools; synthetic conversion tests; public Fbn2 reference processing across 12 conditions and 2,894 trajectories; a fitting/holdout split; and a proposed baseline simulation protocol. The references and conditions must remain distinct. See [reference inventory](../references/hansen/inventory.json), [processing verification](../references/hansen/verification.json) and [calibration verification](../benchmarks/calibration-verification.json).

Not completed: equilibrated baseline trajectories, defensible spatial mapping, an accepted experimental clock, held-out agreement and timestep/replica convergence. The [protocol](../references/hansen/jobs/protocol.json) explicitly records `prepared_not_run_not_calibrated`, `simulation_submitted: false` and `physical_mapping_assigned: false`. Four replicas of eight million steps are a proposed workload; their burn-in is not established.

**First baseline calibration attempt (2026-11-07), status `needs_review`, not accepted.** The protocol's baseline model (fingerprint `a2d9b040…`) was run with the native CUDA backend (mixed precision, RTX 3090): 8 replicas of 24 million steps each (48,000 reduced units, seeds 20261102–20261109), plus 4 replicas at dt = 0.001 (16,000 units) for the timestep check. Two replicas were extended from 16,000 units by Markov continuation with a fresh noise seed. Raw outputs are local and not committed, and no mapping was attached to the model. The analysis used pairs 974–1025/1026 (510/520 kb), the RAD21-2h fit subset and a held-out acquisition, with no refitting:

- **Length is consistent: about 50 nm per reduced unit.** Pair 974–1025 gives 49.7 nm with a replica-bootstrap 95% interval of 44.9–56.8 nm. The value stays within 49–51 nm across the 510/520 kb pairs, burn-ins of 4,000, 8,000, 12,000 and 24,000 units, and the pooled interior-pair estimator.
- **Time fits the training curve but is not robust.** With an 8,000-unit burn-in and a 60–1,200 s window, the fit gives 0.217 s per unit (bootstrap 0.15–0.36). Fit quality: log RMSE 0.016; MSD slope 0.54 (simulation) vs 0.54 (experiment); the optimum is not at the search boundary. The 40–600 s and 100–2,000 s windows agree. The estimate depends on burn-in, though: 0.24, 0.21 and 0.18 s per unit at burn-ins of 4,000, 12,000 and 24,000. At 24,000 the simulated slope drops to 0.45.
- **Not stationary.** Interior 51-bead R² falls steadily from 178 to 156 over 48,000 units; the post-burn-in drift has z = −3.1 (−1.6 after a 24,000-unit burn-in). Rg levels off after about 18,000 units. Single-pair R² is dominated by slow fluctuations.
- **Timestep not converged.** Over matched seeds and window, dt = 0.001 changes interior R² by −5% and the fitted time at fixed length by +18–21%.
- **The held-out test fails, but the failure reflects the data.** The holdout gives log RMSE 0.355 against a threshold of 0.25, with bias −0.35. The two experimental acquisitions themselves differ by a mean log ratio of +0.353 over 60–1,200 s, with slopes 0.54 vs 0.49. No single mapping can pass this criterion as written. Their noise-corrected second moments agree more closely (predicted 0.402 vs observed 0.423 µm²).

The step proposed after this attempt was to equilibrate longer and repeat the dt check, adding dt = 0.0005. Separately, decide with the data owner whether the holdout criterion should account for between-acquisition variability.

**Extended baseline run (2026-11-07, same day), still `needs_review`.** All 8 replicas were extended by Markov continuation to 96,000 reduced units. The analysis discards the first 48,000 units. No mapping was attached to the model.

- **Stationarity is approximately established after about 48,000 units.** Rg levels off at 13.3–13.5, and bond lengths are flat. Interior 51-bead R² fell about 13% over the first half (177 → 154). In the second half, a small downward trend remains that is not significant (z = −1.4). Results barely move across burn-ins of 24,000, 36,000, 48,000 and 64,000 units: length 46.9–48.0 nm and time 0.19–0.21 s per unit. Block autocorrelation analysis is not done; uncertainties are replica bootstrap.
- **Length is about 47 nm per unit, but depends on the estimator.** The protocol's pair estimator gives 47.2 nm for 974–1025 (95% interval 40.6–53.9) and 46.7 nm for 974–1026. Pooling all interior pairs at the same separation gives 51.3 nm, about 9% higher. This means 8 replicas do not fully average the slow fluctuations of one specific pair.
- **Time is about 0.20 s per unit and fits the training curve.** Pair 974–1025 gives 0.205 s (bootstrap 0.13–0.32) and pair 974–1026 gives 0.198 s, both `fitted`. Fit quality: log RMSE 0.034; MSD slope 0.57 (simulation) vs 0.54 (experiment); the optimum is not at the search boundary. The 40–600 s and 100–2,000 s windows agree within 0.193–0.212 s. With the pooled-interior length, the time is 0.278 s per unit.
- **Timestep is converged for well-resolved observables.** Four replicas each restarted from their 96,000-unit state and ran 8,000 units at dt 0.002, 0.001 and 0.0005, with distinct noise. Bead MSD and interior relative-pair MSD agree within 0.5% at lags of 4–400 units, and within 2% at 2,000 units, inside the noise. Bond variance shifts by −0.4% to −0.6%. The single-pair time fit on these short runs differs by 22–30%, but the dt = 0.002 fit hits its search boundary there, so that comparison is too noisy to test the timestep. The earlier 18–21% dt sensitivity was confounded with relaxation.
- **The held-out test fails, unchanged: log RMSE 0.357, bias −0.35.** The two experimental acquisitions differ from each other by the same amount.

**Remaining protocol checks (2026-11-08), using the same 96,000-unit data with no new simulation.** Status is still `needs_review`.

- **The time estimate is limited by the noise model.** Length barely changes with the noise correction. In the table, s scales the localization-noise offset, where s = 1 is the reference's correction (relative-vector error 0.203 µm, taken from the polysim bootcamp tutorial and not measured for this dataset):

  | Noise offset scale s | Length (nm/unit) | Time (s/unit) | Fit log RMSE | MSD slope, sim/exp | Status |
  | --- | --- | --- | --- | --- | --- |
  | 0 (uncorrected) | 49.6 | 0.12 | 0.158 | 0.55/0.34 | shape incompatible, search boundary |
  | 0.8 | 48.1 | 0.162 | 0.092 | 0.56/0.44 | fitted |
  | 1.0 | 47.2 | 0.205 | 0.034 | 0.57/0.54 | fitted |
  | 1.2 | 46.1 | 0.304 | 0.120 | 0.60/0.74 | fitted |

  Values are for pair 974–1025; pair 974–1026 agrees within 3%.

  A ±20% change in the noise parameter therefore moves the clock by −21% to +48%. The shape agrees best at s = 1. An independent measurement of the noise for this dataset would constrain the clock more than additional simulation.
- **Distance distribution.** The comparison passes the simulated pair vectors (scaled by the fitted length) through the same isotropic Gaussian noise model and compares them with the observed |R| histograms. The second moment matches by construction. Mean |R| is 0.621 µm in the simulation, against 0.582 µm for the fit set (95% interval 0.532–0.628) and 0.617 µm for the holdout (0.573–0.665). The simulated distribution is narrower than the fit set's (10th/50th/90th percentiles 0.32/0.61/0.94 vs 0.23/0.52/1.02 µm; KS distance 0.15). It is closer to the holdout's (0.28/0.57/1.01 µm; KS 0.06). This is consistent with cell-to-cell heterogeneity that a single homogeneous chain does not represent. The frames are autocorrelated, so no formal test p-value is claimed.
- **Holdout band.** The fixed-mapping MSD prediction lies inside the fit set's movie-cluster bootstrap band at every lag from 60 to 1,200 s. It lies inside the holdout's band at none of them (prediction/holdout median 0.72). The fit-set experimental curve itself lies inside the holdout band at 0% of those lags. So the two acquisitions differ beyond their own movie-bootstrap uncertainty; this is not just sampling noise.
- **Autocorrelation.**
  - The integrated autocorrelation time (Sokal window) of the pair R² is about 3,300 reduced units (median; 1,600–5,100 across replicas), and about 2,900 units for interior R².
  - The retained 48,000 units give about 8 effective samples per replica and about 70 in total. The 48,000-unit burn-in is about 15 τ.
  - The replica SE of pair R² (26.8 on a mean of 180) is about twice the block and τ-based SEs (12–13). Replica-level variation slower than the window therefore remains, and the replica bootstrap, not overlapping-lag counts, remains the right uncertainty.
  - The pair-vs-pooled-interior length difference (R² 180 vs 152) is about 1 replica SE. It is consistent with sampling noise of the single pair. The pooled estimator is about 13× more precise in this homogeneous model.

Remaining for acceptance:
- a holdout tolerance or acquisition model that accounts for the demonstrated between-acquisition difference;
- an independent estimate of localization noise for this dataset;
- a decision whether to adopt the pooled-interior estimator, valid here because the chain is homogeneous away from its ends, or to add replicas (about 4× for half the pair SE);
- the 5 kb alternative resolution, if 5 kb bins are adopted.

Even after that fit, protein diffusion, residence times, binding probabilities, catalytic rates and transcription parameters need their own observations. One shared clock provides consistent units; it does not infer all those parameters. The [kinetics estimator](../chromatin_studio/kinetics.py) does not turn the interacting model's encounter hazards into measured macroscopic binding constants.

## Literature-timescale model and first ablation set (2026-11-08/09, exploratory)

This is a provisional exploration, not a calibration. It converts literature timescales to reduced hazards with the `needs_review` clock (0.205 s/unit, range 0.13–0.32), so every converted rate scales with that unaccepted clock. Mechanics match `manuscript_20mb` and the Fbn2 baseline (2,000 × 10 kb), so the clock's fingerprint scope applies. Models, source tables, scripts and outputs are local run data (see `LOCAL_DATA.md`), not committed.

- **v1, binding and cohesin.**
  - Residences: activator 13.3 s (Sox2/Oct4 single-molecule tracking), p300 26 s, PRC2 257 s. HP1 and the remaining species are unchanged; each has a recorded reason.
  - Cohesin: 129 bound extruders per 20 Mb, 22 min residence, 0.5 kb/s loop growth.
  - First version scaled on_rate with off_rate. A 41 s pilot showed association became far too slow.
- **v2, all feasible processes.**
  - Association: activator and PRC2 on_rates set from measured effective association, targeting 23.5% and 20% bound.
  - Genes: ON 5 min, base OFF 30 min, one initiation per 10 s while ON, processing 5 min, mRNA half-life 7.1 h.
  - Elongation: clamped at the schema floor of 29 kb/min, about 10× faster than in vivo.
  - Marks: H3K27ac half-life 1.5 h; methyl marks 1 day as a lower bound for "days"; H2AK119ub1 1.5 h (assumption, no source).
  - Nucleosomes: turnover about 1 h at active genes.
  - Rates with no literature value (spreading, catalysis, background nucleosome hazards) were scaled by the same factor as their process. This preserves hypothesis balances, which remain hypotheses.
- **Ablation set.** Baseline plus 11 study ablations (all polymer conditions except `no_confinement`). Each ran 731,350 NumPy steps, about 5 min biological time, as 1 replica with a shared seed, 16–25 ms/step with 8 concurrent. Findings, using the mean over the last 60 s compared with baseline:
  - **Cohesin.** Loops are still growing at 5 min (mean 86 kb, max 215 kb, +10 kb/min).
  - **Removing cohesin** gave the clearest effect: Rg +0.63 units (baseline drift −0.11/min); 10-bead contact probability 0.040 → 0.015.
  - **Removing body affinity** halved protein–protein bonds and expanded the chain by about 0.24 units.
  - **Removing protein binding or chromatin attraction** expanded the chain by about 0.2–0.3 units.
  - **Bound fractions overshot the targets.** The activator settled near 0.55 bound against a 0.235 target; the linear on_rate assumption fails. HP1 is about 0.98 bound and p300 about 0.57. PRC2 (4 molecules) bound 0–1 molecule. Bound fractions therefore still need iterative tuning.
  - **Slow processes barely moved.** Marks and nucleosome occupancy changed by a few beads.
  - **Transcription was not exercised.** Two genes turned ON, giving 26 initiations; no transcript completed, because transit takes about 4 min.
  - **No measurable effect.** `no_regulatory_gain`, `no_body_response` and `no_speckle_processing` produced no measurable change. The last two gave identical trajectories.
  - **Noise.** All other differences in gene, mark and bound-fraction values are within single-replica trajectory divergence. With 1 replica there is no noise estimate, and polymer observables are still relaxing (τ ≈ 11 min biological time).

- **v3 model: nucleus, LAD tethers and occupancy-dependent kinetics (2026-11-09).**
  - **Nucleus and LADs:** a 5 µm nucleus (105.9 units) whose envelope cuts the 20-unit territory at x = 15. The three H3K9me3 domains (beads 80–249, 720–899, 1450–1619) serve as LAD tethers. Each tether attaches at 1/min within 71 nm of the envelope and detaches at 1/h. Attachment needs H3K9me3 and an occupied nucleosome; vacant sites detach 10× faster. These hazards are assumptions.
  - **Activator:** occupied-site release ×300. Basis: Gal4 dwell is reduced "by orders of magnitude" on nucleosomes (Donovan et al. 2019 EMBO J), and nucleosomes accelerate dissociation up to ~1000× (Luo et al. 2014).
  - **Nucleosome readers and enzymes:** need an occupied site (vacant capture 0) and release 10× faster from vacant sites; this is an assumption.
  - **Pioneer kinetics not used:** Reb1/Cbf1 dissociation-rate compensation (Donovan et al. 2019 eLife) is recorded but not applied, because the model has no pioneer species.
- **Retuning bound fractions.** Two pilot rounds were run, 60 biological seconds each, warm-started from equilibrated Fbn2 conformations.
  - **Round 1:** 5 on_rate brackets. The occupancy kinetics collapsed the activator's bound fraction to 0.01–0.06, because the ×300 release makes most encounters transient.
  - **Fitting:** HP1 and PRC2 were fitted on logit(f) against log on_rate. PRC2 used the equilibrium prediction k_on,eff/(k_on,eff + k_off), because it relaxes over about 190 s. The activator fit was noise-limited, so its on_rate came from the linear scaling of effective association.
  - **Round 2 (tuned model):**

    | Species | Bound fraction | Target | Note |
    |---|---|---|---|
    | Activator | 0.19 / 0.24 | 0.235 | on_rate 1.4; mean completed dwell 0.7–0.8 s, not the 13.3 s SMT residence |
    | HP1 | 0.48 / 0.61 | 0.5 | target is an assumption |
    | p300 | 0.43 at 2.5× on_rate | ~0.54 | final on_rate 3.9×, chosen by log-odds slope |

  - **Activator dwell mismatch:** with occupied sites dominating, matching both the bound fraction and the SMT residence would need far more accessible sites, or a pioneer-like occupied-site release. This is an open modeling question, not a tuning failure.
  - **Outputs:** the tuned model and tuning report are in `literature-kinetics/` (`model-literature-v3-tuned.json`).
- **The 60 s pilots underestimated the 5-minute state.** Bound fractions kept rising through the run. Two full 5 bio-min baselines at the round-2 rates ended (240–300 s window, 2 replicas) at:

  | Species | Bound fraction | Target |
  |---|---|---|
  | Activator | 0.52 / 0.66 | 0.235 |
  | HP1 | 0.86 / 0.78 | 0.5 |
  | p300 | 0.95 / 0.97 | ~0.54 |
  | Writer | 0.97–1.0 | no target |
  | PRC2 | 0 | 0.2 |

  They are in `ablation-v3-5min/baseline-r*`. The first paired ablation launch was stopped after 1.3 h to avoid 11 h of runs at mis-tuned rates.
- **Tuning round 3** (6 variants × 5 bio-min, `literature-kinetics/tuning-r3`). Each fit used the 240–300 s means:
  - **HP1:** well determined (logit slope 2.2, residual 0.23); fitted on_rate 0.26.
  - **p300:** 0.59 at on_rate 0.028, so it was set to 0.025.
  - **PRC2:** with 4 molecules the fraction ranges 0–0.75 per run, mean about 0.16 over 8 runs; left unchanged.
  - **Activator:** stayed at 0.5–0.8 for every on_rate from 0.7 to 1.4. It appears to saturate the ~28 vacant sites, where release is not accelerated; 0.6 × 50 molecules ≈ 30. That is the expected consequence of Donovan-style occupied-site release: long dwells happen only at nucleosome-free sites, so site supply rather than association sets the bound fraction. Remodeler eviction may also add vacant sites over time; nucleosome occupancy fell from 0.988 to 0.986.
- **Tuning round 4.** 8 × 5 bio-min runs (`literature-kinetics/tuning-r4`), with HP1 at 0.26 and p300 at 0.025, scanning the activator on_rate.
  - **Activator response is switch-like:** 4–5 min bound fraction 0.50 at on_rate 0.7, 0.28 at 0.35, 0.02–0.05 at 0.175, and below 0.01 at 0.044 or less. This is consistent with positive feedback: TF-recruited remodeler eviction, plus long dwells only at vacant sites.
  - **Other species across the scan:** HP1 0.47–0.59 (target 0.5); p300 0.56–0.69 (target ~0.54); PRC2 averages about 0.14 (target 0.2; 4 molecules).
  - **Final rates:** `model-literature-v3-tuned2.json` uses activator 0.32 (log-odds interpolation toward 0.235), HP1 0.26, p300 0.025 and PRC2 0.00286 (with the tuning report).
  - **Caveats:** the targets are matched at 4–5 bio-min after a cold protein start, not at a proven steady state. Because the activator's response is steep, expect replica spread.
- **Ablation set v3b (complete 2026-11-10; 16/16 runs, 31 ms/step with 8 concurrent).** It uses the tuned-2 model; output is in `ablation-v3b-5min/` (`summary.json`, `summary.csv`). All values are means over 240–300 s and 2 paired replicas.
  - **Baseline bound fractions:** activator 0.19 (target 0.235), HP1 0.55 (0.5), p300 0.74 (0.54; still high), writer 0.97, PRC2 0 (4 molecules).
  - **Cohesin.** Removing cohesin gave the clearest effect again: 10-bead contact probability fell from 0.040 to 0.013, and Rg rose from 12.7 to 13.1.
  - **Occupancy-dependent access.** Removing it raised the activator from 0.19 to 0.97 bound. In this model, occupied-site release is what limits activator binding.
  - **Tethering is conformation-dependent.**
    - Replica 0 held about 13 LAD1 beads at the envelope (LAD1 within 1 unit of the envelope: 3.5%; about 0 without tethers). Replica 1 had no LAD near the envelope, so it had no attachments.
    - LAD2 and LAD3 never reached the periphery in 5 minutes: the territory touches the envelope only in a small cap.
  - **Not established with 2 replicas:**
    - **Activator under `no_tethering` and `no_nucleus`:** it reached 0.34 and 0.28. Replica 1 had no attachments in either arm, yet differed by 0.06. That difference is stochastic divergence, which shows the noise scale of this switch-like species.
    - **H3K27ac:** +8 to +12 marked beads in nearly every condition. This points to a low baseline rather than many separate effects.
    - **PRC2:** 0–0.375 with 4 molecules.
    - **Transcription:** 0–25 initiations.
  - **What would make the tethering and periphery questions answerable:**
    - Place the territory so it overlaps the envelope more.
    - Start LAD domains near the periphery, as LADs are positioned in vivo.
    - Run several more replicas and tens of minutes.
    - Use a larger p300 molecule pool, or lower its on_rate, if its bound fraction matters. Conditions: baseline, `no_tethering`, `no_nucleus`, `no_nucleosome_access`, `no_nucleosome_turnover`, `no_cohesin`, `no_protein_binding` and `no_body_affinity`. Each condition has 2 replicas of 731,350 steps (about 5 biological minutes), in a paired design: replica k uses seed 1000+k and Fbn2 warm start r{k} in every condition. `ablation-v3-5min/` keeps only the two round-2-rate baselines. `analyze_ablation_v3.py` reports replica half-ranges and flags deltas that exceed them.

Next concrete step: analyze `ablation-v3b-5min` once it completes (`analyze_ablation_v3.py`). For transcription and mark questions, start runs from a pre-equilibrated polymer and cohesin state, and use replicas and longer windows (tens of minutes to hours), or GPU-native chemistry.

## GPU and scale status

The [OpenMM adapter](../chromatin_studio/openmm_backend.py) performs stochastic integration while host code calculates mechanical forces, reaction searches and RNA motion. Coordinates, forces and mobilities cross the host/device boundary every integration substep. Measured on an RTX 3090 (2026-11-07), this makes CUDA *slower* than the NumPy engine: 2.8–3.6 vs 2.1 ms/step for the 2,000-bead baseline.

**Native bare-polymer backend (2026-11-07).** [`openmm_native.py`](../chromatin_studio/openmm_native.py) expresses the engine's backbone, bending, soft-repulsion and soft-wall terms as OpenMM forces, and integrates them with the same Euler–Maruyama update entirely on the device. It accepts only models whose reaction step is a no-op. Proteins, marks, state interactions, bodies, cohesin, genes, regulatory regions, transcription and nucleosome dynamics are refused with an explicit error. Evidence on the RTX 3090 with the 2,000-bead Fbn2 baseline:

- Forces and energies match the engine to about 1e-15 relative on OpenMM Reference (double precision), and to about 1e-6 on CUDA mixed precision. This holds for relaxed, stretched/wall-penetrating and overlapping conformations ([tests](../tests/test_openmm_native.py)).
- Comparing 8 seeds per backend (10k burn-in + 40k steps), bond length/variance, bending, Rg, single-bead MSD and the all-pairs 510 kb separation MSD at lags of 200/2,000/10,000 steps all agree within 0.3% (|z| ≤ 1.1).
- Throughput is 60 µs/step in mixed precision, about 35× the NumPy engine. One replica saturates the GPU, so concurrent replicas do not raise aggregate throughput.

Trajectories are statistically equivalent to the NumPy engine, not identical: OpenMM draws its own noise.

**Full-model engines (2026-12-25).** [`openmm_coupled.py`](../chromatin_studio/openmm_coupled.py) expresses every force of the complete model as native OpenMM forces and runs the reference reactions on the host once per reaction interval; [`compiled.py`](../chromatin_studio/compiled.py) does the same in a compiled CPU loop. Force parity and statistical equivalence are established on CPU (entry of 2026-12-25 above). **The OpenMM coupled engine has not been run on a GPU**, so there is still no full-model GPU speed or GPU validation.

The [schema](../chromatin_studio/schema.py) permits 4,000 chromatin beads, 6,000 chromatin/protein particles and 5,000 individual RNA records. Therefore:

- 20 Mb at 10 kb per bead uses 2,000 chromatin beads and is supported.
- 20 Mb at 5 kb per bead uses 4,000 chromatin beads and reaches the chromatin limit.
- At 200 bp per bead, the maximum chromatin span is 0.8 Mb, subject to the total particle limit.
- 20 Mb at 200 bp per bead needs 100,000 chromatin beads and is unsupported. Increasing a schema constant alone is not a scaling implementation.

## Next milestones and completion criteria

This order is a proposed continuation plan. Follow the user's current priority rather than automatically starting all items.

| Priority | Work remaining | Completion evidence |
| --- | --- | --- |
| 1 | Complete the GitHub source release | The source is on the public remote. The first web upload committed the numbered upload folders; the 2026-11-07 layout fix restores the intended flat tree (see below). Remaining: merge the fix, confirm GitHub Actions passes, and select a license. |
| 2 | Complete baseline physical calibration | First attempt and 96,000-unit extension run 2026-11-07 (`needs_review`, see above; stationarity and dt now largely addressed, holdout fails on between-acquisition variability). Remaining: run the matching model, establish stationarity, constrain length, fit MSD shape/time, evaluate held-out data, and record uncertainty plus timestep dependence. Attach a mapping only after the declared acceptance criteria pass. |
| 3 | Calibrate and isolate biological mechanisms | Fit protein mobility/residence and transcription independently; compare controlled binding, mark, extrusion and transcription limits before combining all mechanisms. Record which published observables have actually been reproduced. |
| 4 | Validate and optimize cluster/GPU execution | Run acceptance checks and end-to-end throughput measurements on real hardware. Bottleneck forces now have compiled-CPU and native-OpenMM kernels with parity and convergence checks on CPU and one force, restart and speed check on an RTX 2060 (2026-12-25), where the GPU was no faster than the compiled CPU engine at ~2,000 particles; a statistical comparison on the GPU, a faster reaction step and a larger system remain before claiming GPU acceleration. |
| 5 | Support larger nucleosome-resolution systems | Demonstrate memory, neighbor-search, reaction, rendering and output scaling on increasing workloads; validate physics before raising bounds toward 100,000 beads. |
| 6 | Extend missing biology when it answers a specified question | Examples include emergent bodies, RNA chains/interactions, polymerase traffic, mechanochemical remodeling and paired spatial alleles. Define the representation and observables before implementation. |

Portable installed-package assets are also unfinished engineering work (exact restart checkpoints were added on 2026-12-25). The current reliable distribution method is a source checkout. `pyproject.toml` currently packages Python code while the server expects sibling `static`, `tutorial` and reference directories.

## Publication and private context

On 2026-11-06 the user authorized public release of the complete tool, examples, tutorial and handoff, excluding the full manuscript. The project is now a Git repository linked to the existing public `CHB-Bohrer/chromatin-studio` remote. Citation metadata, ignore rules, source-checkout instructions and Python/Node CI have been added. A fresh source copy passed 235 Python tests (2 GPU hardware skips), 75 interface tests and an independent app/tutorial launch check; see [release verification](../benchmarks/public-release-verification.json). GitHub Actions has not run yet. A code license awaits the maintainer's selection.

**Upload and layout fix (2026-11-07).** The release was uploaded through the GitHub website in four batches. Those commits kept the numbered batch folders (`01-application/` … `04-tutorial-narration/`) and the local upload helpers, and omitted the hidden `.gitignore` and `.github/workflows/tests.yml`. That broke relative paths in the code, tests and documentation. The fix moves every file to its release path with history-preserving renames, removes the upload helpers and adds `.gitattributes` to keep LF line endings on Windows. Afterwards 274 of the 276 release files are byte-identical to the v0.10.0 upload manifest at their intended paths. The original ignore and CI files were not available, so they were rewritten (Python 3.10/3.12 unit tests, NumPy acceptance validation and Node interface tests) and are not byte-identical to the release.

Manuscript hypothesis examples, short source attribution/questions and tutorial scenes are intentionally included under that authorization. The source PDF and any full-text extraction are excluded. A file/archive audit found no complete manuscript in the tool tree. Personal absolute narration paths in two generated metadata files were normalized, with original/published hashes recorded in [publication metadata](../tutorial/publication-metadata.json). Public reference datasets keep their own attribution and license records. See [release scope](RELEASE.md).

This handoff intentionally omits manuscript content, personal paths and machine-specific process IDs. Local session notes are maintained outside this project directory. They are optional context, not a prerequisite for using the public code or proof that a process is still running.

## Updating this status

After each substantive increment, update the date, feature status, evidence and next action together. Preserve explicit distinctions between implemented, tested, fitted and planned. Record the actual environment and source identity with new results. Do not carry forward a success count from an earlier version as fresh verification.

The handoff and source-release preparation were added on 2026-11-06 after the v0.10 feature and tutorial checks. Release packaging does not establish a new empirical calibration, GPU result or biological validation.
