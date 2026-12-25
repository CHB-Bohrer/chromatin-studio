<!--
Section: Calibration to physical units
Update when: a calibration attempt is run, accepted or rejected, or the calibration tools change.
Code: chromatin_studio/calibration.py, chromatin_studio/kinetics.py, chromatin_studio/components/core.py (PROVISIONAL_CLOCK, NUCLEOSOME_CLOCK),
      references/nucleosome_msd/ (200 bp clock: reference.json, run_clock200.py, fit_clock200.py).
Sources: docs/PROJECT_STATUS.md "Physical calibration is unfinished", references/hansen/, docs/JUSUF2026.md (source calibration and this engine's 1 kb clock),
         tools/calibration/jusuf2026-clock/, tools/bead_interior_cost.py, tools/calibration/bead-interior/ (bead-interior calibration).
Contact calibration subsections: tools/calibration/contacts/ (chain_params.py, chain_cpu.py, chain_gpu.py, run_reference.py, scan_contacts.py,
         polymer_match.py, relaxation.py, polymer_grade.py, reference_compare.py, production.py), chromatin_studio/sampling.py.
Sox2 locus subsection: chromatin_studio/loci.py, chromatin_studio/components/sox2_locus.py, chromatin_studio/components/sox2_grade.py,
         chromatin_studio/sampling.py (the label), chromatin_studio/contact_response.py,
         references/sox2/, references/zuin2022/, tools/calibration/sox2-locus/, tools/calibration/zuin2022/, docs/SOX2_LOCUS.md.
-->

# Calibration: from reduced units to nanometres and seconds

::: {.box}
**Short version.** Two clocks exist, neither accepted. The 1 kb model fitted to live-cell tracking of the Fbn2 locus in the source's own geometry (one 70,000-bead chain) gives **21.3 nm per bead and 3.40 ms per reduced unit**, with a range of 1.9 to 4.0 ms between the two acquisition sets, and up to 4.7 ms once the drift during the run and the choice of fit window are counted. These are working values and **preliminary**: the 515 kb scale had not relaxed, its distance was still falling 5% during the run, and the same fit on the last quarter of the frames gives a time 14% longer than on the first. An earlier fit in a 2 Mb box (47.1 nm, 0.0755 s) belonged to the small box and is superseded. An older 10 kb fit gave 47 nm and 0.2 s. A polymer clock fixes units only; the processes inside each 1 kb bead (binding, release, marks, turnover) need their own calibration, planned below in three tiers. Raw contacts of the 1 kb chain and the 200 bp reference used to differ several-fold; the cause is found (a reference chain that was too stiff, and unequal volumes), a new reference chain brings them within a factor 1.4 in short preliminary runs, and the research-grade runs are specified but not yet run.
:::

## The method

The calibration fixes length first, then time:

1. **Length.** Choose two beads separated by the same genomic distance as two labelled sites in the experiment (here 510–520 kb). Match the simulated mean-square separation to the measured one. That gives nanometres per reduced length unit.
2. **Time.** Compute the mean-square displacement (MSD) of that separation over lag time in the simulation and the experiment. Find the single time scale that makes the curves overlap. That gives seconds per reduced time unit.
3. **Hold out.** Test the fixed mapping, without refitting, on a separate set of movies.

The reference data are the public Hansen-lab Fbn2 measurements: 12 conditions and 2,894 trajectories, processed and kept separate. The fitting set has 424 trajectories from 74 movies; 113 trajectories from 18 other movies are held out.

## What the runs found

**[Preliminary]** by the standard of Section 10 (8 replicas where a reference needs 16, relaxation time not measured, one kind of starting state, no size check), and superseded by the 1 kb clock below. Its burn-in and time-step checks were done and are recorded.

The baseline model (2,000 beads × 10 kb, cohesin depleted) was run with 8 replicas to 96,000 reduced time units on a GPU, discarding the first 48,000 as burn-in.

- **Stationarity.** Approximately reached after 48,000 units; results barely move for burn-ins of 24,000 to 64,000.
- **Length.** 47.2 nm per unit (95% interval 40.6–53.9). Pooling all interior bead pairs at the same separation gives 51.3 nm.
- **Time.** 0.205 s per unit (bootstrap 0.13–0.32). The MSD slope matches well (0.57 simulated against 0.54 measured).
- **Time step.** Converged: halving or quartering $\Delta t$ changes bead and pair MSD by less than 0.5%.
- **Held-out test fails** (log error 0.357 against a threshold of 0.25). But the two experimental acquisitions differ from **each other** by the same amount, so no single mapping could pass this test as written.

![**The clock depends on the noise model.** Fitted seconds per reduced time unit (left axis, bars) and fit error (right axis, line) when the assumed localisation-noise offset is scaled by $s$; $s = 1$ is the reference correction. A ±20% change in noise moves the clock by −21% to +48%, while length barely changes. Values from `docs/PROJECT_STATUS.md` (2026-11-08).](figures/cal-noise.svg){#fig:noise width=80%}

## The 1 kb model: source calibration and this engine's clock

Jusuf et al. (2026) calibrated their own simulation in the same way: the bare chain (no extrusion, no attraction), two monomers 515 kb apart, fitted to the Fbn2 data in cohesin-depleted cells. They report about **21 nm per 1 kb monomer**, **48 µs per integration step** and, with their extrusion settings, **550 bp/s per cohesin leg**.

These numbers do not carry over directly. Their 48 µs is per step of a different integrator, with its own mass and friction, so the 1 kb model needs its own clock fitted to the same data.

**The first 1 kb fit (2026-11-30, GPU, 4 replicas of 85 million steps).** It gives **47.1 nm per bead** (95%: 46.8–47.8) and **0.0755 s per reduced unit** (95%: 0.072–0.079), with a good fit to the training data (log error 0.058). The length check fails for a clear reason: in one 2 Mb unit at the source's density the sphere is small, and the 515 kb pair already fills it. The local chain does match the source: extrapolating its short-range statistics gives **21.2 nm per bead against their 21 nm**. So the clock above belongs to the small test box, not to the model. The fix is to run the source's own geometry: one 70,000-bead chain (35 copies of the unit) in a sphere of radius 38.2, with no periodic copies. A time-step check showed $\Delta t = 0.008$ is slightly too large (bond length off by 0.05%, 5 standard errors), so two trajectories at $\Delta t = 0.004$ are needed, about 20–43 hours on the project's GPU. The scripts are in `tools/calibration/jusuf2026-clock/`. The run started on 2026-12-01 and was interrupted twice (an application update ended the processes; later a device-wide CUDA error), so it now continues from its last saved frames. **Result (2026-12-06, both trajectories complete, 250,000 production units each).** The length is **21.2 nm per bead** (95%: 20.6–21.8), matching the source's 21 nm. Fitted to the pre-registered fit half of the acquisitions, the time is **4.01 ms per reduced unit** (95%: 3.59–4.47; 16 µs per step at Δt = 0.004); the two trajectories agree within 4% and the fit is good (log error 0.053, slopes 0.50 against 0.57). The held-out half fails at that clock (log error 0.42), but not because the model has the wrong shape: the held-out acquisitions themselves show a 1.5-fold larger MSD at every lag, and fitted on their own they give 1.92 ms per unit with an equally good fit (0.036). The model therefore fits each acquisition set; the data differ between them. Fitted to all acquisitions together the clock is **21.3 nm and 3.40 ms per reduced unit**, adopted as `KB1_CLOCK` (status needs review) with the range 1.9–4.0 ms: time is known to about a factor of two until the acquisition difference is understood.

**How well was this run sampled? [Preliminary]** Not well enough at the scale it was fitted on, and the saved frames show it (`tools/calibration/jusuf2026-clock/sampling_70k.py`, run on 2026-12-25 on both trajectories: 2,501 frames each, 66 chain segments, no repeated frames where the parts join). The vector between two loci 515 kb apart had barely turned over: it still holds 0.93, 0.90, 0.85 and 0.79 of its correlation at lags of 12,400, 31,200, 62,400 and 124,900 time units. The loss grows as the square root of the lag, which would reach 1/e near 1.2 million time units, close to the 1.4 million that the law measured at 5 to 20 kb gives (Section 10). The run sampled 250,000 after a burn-in of 100,000, so about 0.2 and 0.08 relaxation times where the standard asks for 10 and 5. And the distance was still changing: the mean-square distance at 515 kb fell in every quarter of the run (919.5, 905.8, 887.5, 874.0 in reduced units; second half against first −3.5%, 2.2 standard errors over the chain segments). From the first tenth of the frames to the last it fell 4.7% at 300 kb and 6.3% at 515 kb, while separations up to 200 kb changed by under 2% and not significantly. The burn-in rule, a levelled distance at 515 kb, was too weak for a drift this slow. The pair also lies beyond the 448 kb at which this chain's sphere begins to shorten distances.

**What that does to the clock (measured, 2026-12-25). [Preliminary]** The fit takes its time from how fast the two loci move at lags of tens of seconds, which is local motion and is relaxed, and its length from the mean-square distance at 515 kb, which is not. The same fit was therefore repeated on each quarter of the saved frames (`analyze_70k.py --frames`, both trajectories together, fitted to the fit half of the acquisitions; a quarter's lags reach only about 100 s, so these fits use a window of 20 to 80 s, and all frames were fitted once with that window for comparison):

| Frames | ⟨R²(515)⟩ | Length (nm) | Time (ms per unit) |
|---|---|---|---|
| All | 893.1 | 21.20 (20.64–21.77) | 4.41 (3.93–4.90) |
| First quarter | 920.2 | 20.89 (20.27–21.49) | 4.11 (3.63–4.66) |
| Second quarter | 900.5 | 21.12 (20.49–21.79) | 4.32 (3.82–4.92) |
| Third quarter | 881.6 | 21.34 (20.67–21.96) | 4.54 (4.01–5.09) |
| Fourth quarter | 870.1 | 21.48 (20.85–22.10) | 4.70 (4.16–5.27) |

Brackets are 95% ranges from resampling chain segments; they do not include the drift. Source: the owner's PC, code 422aba6, same source snapshot, model and trajectories as the original analysis; every fit ends with status fitted, log error 0.051 to 0.062, and the holdout half misses at 0.43 in all of them, as before. From the first quarter to the last the length rises 2.8% and the time per unit 14%, in one direction and in both trajectories, and it has not levelled off. That is what the scaling predicts for a 5.4% fall of the distance (length as its power −1/2, +2.8%; time as its power −2, +12%).

**Three numbers for the same run, and what the range now is.** These values are not directly comparable with the working 3.40 ms, because three things differ. (1) *Which acquisitions.* The fit half alone gives 4.01 ms, the holdout half alone 1.92 ms and all acquisitions together 3.40 ms (all frames, window 20 to 200 s); the working value is the third, and the 1.9 to 4.0 ms quoted so far is the first two. The table is the fit half only, so its reference is 4.01, not 3.40. (2) *Which lags.* On the same frames and acquisitions a window of 20 to 80 s gives 4.41 ms where 20 to 200 s gives 4.01, 10% more: the model's curve and the measured one do not have the same slope, so the clock depends on the lags it is fitted over. (3) *Which part of the run.* 4.11 to 4.70 ms across the quarters, ±7% around the all-frames value, still rising. So the stated range was too narrow at its upper end: it is 1.9 to 4.0 ms between the two acquisition sets, and up to 4.7 ms once the drift during the run and the choice of fit window are counted; and since the drift has not stopped, 4.7 is not a bound. Applied to the all-acquisition value, the same relative shifts would put it near 3.6 ms in the last quarter (an estimate, not a refit). **21.3 nm and 3.40 ms remain the working values in the code and are preliminary; the drift biases them low, the time more than the length.** Use them to convert units, do not fit to them, and quote a time in seconds with this range. No further trajectory of this length could settle the 515 kb scale; ten relaxation times would be about 12 million time units, 18 days of GPU time per trajectory. What could: a second fit to a pair of loci 150 kb apart (Mach et al. 2022, Nat Genet 54:1907), which relaxes about nine times faster and fits on a processor. That choice is with the owner.

![**The 1 kb clock in the source geometry.** (a) Relative MSD of the Fbn2 515 kb pair in RAD21-depleted mESC (Gabriele et al. 2022; points) for the pre-registered fit half, the holdout half and all acquisitions, with the 70,000-bead model mapped by the clock fitted to each (lines). (b) Time per reduced unit: each trajectory and both together, fitted to the fit half (bootstrap over chain segments, 95%), and the values from the holdout half and from all acquisitions.](figures/cal-1kb-clock.png){width=100%}

**What the clock means for the proteins.** At 3.40 ms per unit (preliminary), one step of Δt = 0.004 is 14 µs and the CPU engine (about 28 ms per step for `coarse_1kb`) runs about 2,000 times slower than real time. Measured residences become release rates per reduced unit as 3.40 ms / residence: HP1α in heterochromatin about 7 s (Müller et al. 2009, Biophys J 97:2876) gives 4.9 × 10⁻⁴; Sox2 at specific sites 13.3 s and elsewhere 0.82 s (Chen et al. 2014) give 2.6 × 10⁻⁴ and 4.1 × 10⁻³; p300 about 26 s (Ferrie et al. 2023) gives 1.3 × 10⁻⁴. The `coarse_1kb` placeholders (0.4 per unit, about 9 ms) are hundreds of times faster. Free protein diffusion of a few µm²/s is about 20–30 in reduced units (D × 3.40 ms / (21.3 nm)²) against 0.5–0.8 in the model, which would need a time step about five times smaller. Moving the proteins to these values changes the model's behaviour and its speed, so it is a separate, explicit step (not yet taken): the release rates above, association hazards fitted to measured bound fractions (Sox2 0.24, p300 0.51), and a choice between physical protein diffusion and a slower, cheaper search.

Their settings imply a mean cohesin residence of about 4.5 min away from CTCF, against roughly 22 min measured for cohesin overall (Hansen et al. 2017). Residence differs between cohesin populations and conditions, so this is an open point to revisit when the fit is in, not a verdict on either value. Separately, a clock scan of the 200 bp model against single-nucleosome motion is under review; at kb scales the two resolutions differ by about a factor of two in spatial size, which the 1 kb fit will test directly.

## What is needed to accept the polymer clock

- The 70,000-bead fit above, with its built-in checks: length near 21 nm, and with the fitted clock the cohesin speed of 550 bp/s should reproduce the source's looping in seconds.
- A held-out criterion that allows for the measured difference between acquisitions.
- An independent measurement of localisation noise for this data set (this would constrain the clock more than more simulation).

## A second clock at one nucleosome per bead (200 bp)

**[Preliminary]** 4 replicas where a reference needs 16; only one replica finished at half the time step; relaxation time not measured.

At 200 bp per bead the reduced mechanics are the same, but the length and time scales are different. They were fitted separately (2026-11-26, status `needs_review`):

1. **Length from geometry, not fitted.** In the engine a bead's excluded-volume diameter equals the rest bond length (0.85 units). Setting that diameter to one nucleosome core (11 nm) gives **12.94 nm per unit**.
2. **Domain size from a measurement.** Live-cell nucleosomes stay within a constraint radius of about 132 nm (Iida et al. 2022, corrected 2025). The calibration chain is 2,000 nucleosomes (400 kb) inside a soft wall of that radius. **[Assumption]** That domain size implies 0.34 mM nucleosomes, which lies inside the 0.13–0.5 mM range from the literature, a consistency check that did not have to pass.
3. **Time fitted to nucleosome motion.** The target is the HeLa single-nucleosome MSD, 0.018 t^0.44 µm² over 0.05–0.5 s (Shinkai et al. 2016). The simulation is passed through a model of the camera before comparison: positions are averaged over the 50 ms exposure (**[Assumption]** exposure equals frame interval) and 15.6 nm localization noise is added.

**Result:** about **13.4 µs per reduced unit** (replica bootstrap 9.5–17.8 µs), with log error 0.049 and MSD slope 0.48 against 0.44 measured. At $\Delta t$ = 0.002 that is about $4\times10^7$ steps per second of biological time, so this resolution suits questions on the scale of seconds. A fully flexible chain cannot match the curve shape, so the bending stiffness was kept. As at 10 kb, the camera model dominates the uncertainty: dropping the blur gives 36 µs and dropping the noise gives 9 µs.

![**The 200 bp clock.** Left: measured single-nucleosome MSD (diamonds) and the simulated MSD after the camera model at the fitted clock, for the stiff chain used (blue) and a fully flexible chain at its own best fit (orange), 4 and 2 replicas. Right: at the same lags, the centre of a 10 kb block of the 200 bp model moves about 10× more than one bead of the Fbn2-fitted 10 kb model. The two clocks are not consistent. Data: `data/clock-200bp.json` (runs of 2026-11-25/26).](figures/cal-200bp.svg){#fig:cal200 width=100%}

**Why the disagreement matters.** A 10 kb bead should move like the centre of the 50 nucleosomes it stands for. It moves about 10× less, which means its friction is about 30× higher than coarse-graining the nucleosome model would give. The 10 kb clock is therefore trustworthy only on the minutes-scale window it was fitted to. To switch between resolutions, the coarse model has to be refitted to match both this short-time reference and the Fbn2 curves. The optional nucleosome attraction (Section 2) is a candidate for the extra slowing at long times. This is the basis of the proposed multiscale design, with coarse beads that carry an explicit list of their nucleosomes (`docs/MULTISCALE_DESIGN.md`).

## Calibrating what happens inside a 1 kb bead

A polymer clock gives consistent units; it does not calibrate protein binding, marks or transcription. In the 1 kb model those processes live on the nucleosome sites inside each bead, and their coarse-graining rules (Section 4) carry free scales. The plan has three tiers, each run one mechanism at a time as the component studies already are.

1. **Site-level rates from experiments.** Rates that belong to one nucleosome come from single-molecule and live-cell measurements: factor binding and release from nucleosomal versus naked sites, reader residence on marked arrays, nucleosome turnover. These are the experiments Section 10 already compares against (Donovan et al.; Kilic et al.), extended to human factors.
2. **Coarse-graining factors from the 200 bp reference.** For each rule that maps sites to a bead (per-site binding hazard at a 1 kb bead, attraction weight, spreading weight, remodeler sharing) run the same question twice: in the 200 bp reference, where each nucleosome is its own bead and has the tier-1 rates, and in the 1 kb model. Choose the single 1 kb factor that reproduces the reference's observable (bound fraction and residence for binding; contact frequency between marked domains for attraction; domain growth for spreading). Each is one short scan on the CPU. The 200 bp runs only need to cover a window of tens of kb, because they calibrate local rules.
3. **Predictions to test the whole.** With the factors fixed, the combined 1 kb model is compared with data it was not fitted to, such as HP1α residence against mark density at 1 kb, Fbn2 looping with cohesin, or bursting at an enhancer-driven gene. Only these count as tests of the model.

The order is: polymer clock (in progress), then binding (tier 1 and 2 for one human factor), then marks and readers (rerun the HP1α study at 1 kb), then nucleosome turnover and remodeling, then transcription. Each step needs its own data; the computational cost is small next to the 3D runs, because the reaction bookkeeping is about a tenth of a step (Section 4).

### Bead-interior calibration: how the experiment works and how it was tested (2026-12-06)

**[Preliminary]** on three counts: the time step and the confinement radius (on which arrival from bulk depends) were not varied, and the reference chain's relaxation time was not measured. The replica counts, the held-out tests and the independent second run meet the standard.

A 1 kb bead holds five nucleosome sites. With three site kinds (no nucleosome, unmodified, one mark) that is 3⁵ = 243 interior states, and more with a second mark. The 1 kb model cannot see where inside the bead a reader is; it only needs, for each interior state, how long a reader stays on the bead once it arrives and how often it arrives. The calibration measures those two numbers in a model that does see every nucleosome, and stores them in a table the 1 kb model reads.

**The experiment, step by step** (figure below; code in `tools/calibration/bead-interior/`).

1. *Reference system.* A chain of 15 nucleosomes, one bead per nucleosome, read as three 1 kb beads of five sites. The middle bead is the test bead; its sites are set to one count class (for example 2 unmodified and 3 H3K9me3), in a random arrangement. The two flanking beads are random, so the test bead is measured in varied surroundings. The chain moves under the engine's own forces (bond 1.0, bond stiffness 30, bending 0.5, chromatin diffusion 0.02, confining sphere of radius 5) and holds one reader (diffusion 1.0, radius 0.28).
2. *Binding rules.* Each time step (0.01) the reader first may release its site (that site's release rate), then, if free, may bind any site within the capture distance (1.28), with hazard h × the site's affinity; competing sites are chosen in proportion to their hazard. These are the engine's rules unchanged: Panel a of the second figure below shows that this batched copy reproduces the CPU engine on the 12-nucleosome arrays of the HP1α study within 3–9% for residence, association and bonds per episode.
3. *Recording.* Every bond is logged as (site, bind time, release time). Thousands of replicas run side by side (PyTorch, CPU), each for 4,000–5,000 time units.
4. *Scoring a visit.* Bonds on sites of the test bead separated by gaps shorter than 1.0 are joined into one visit: rebinding inside the bead within that time is part of the visit, as rebinding within a camera frame is in the single-molecule experiments (the same rule as the HP1α study). The bead **residence** τ is the mean visit length; the **arrival rate** kon is the number of visits that start from bulk divided by the time the reader spent searching in bulk. Standard errors: τ from the visit-to-visit spread (√n), kon from the count of arrivals (Poisson).
5. *What the 1 kb rule would say.* The engine's own per-site rule gives a bead a capture hazard proportional to the summed affinity A of its sites and a residence equal to one bond's mean dwell. Both are compared with the reference after dividing by the value at the top class (all five sites of the factor's strongest kind), so the factor's own rates keep their meaning.
6. *The table.* For each class, the capture factor is (reference arrival / rule arrival) and the release factor is (rule residence / reference residence), both relative to the top class. The engine multiplies a bead's capture hazards and its bonds' release rates by these factors, read from the bead's current state (`bead_rate_table`).

![**How the bead-interior calibration experiment works.** (a) The reference chain: 15 nucleosomes, read as three 1 kb beads; the test bead holds one count class, the flanks are random; one reader per replica. (b) What the 1 kb model needs from it. (c) The bond log of one real replica (HP1-like reader, test bead with two unmodified and three H3K9me3 sites): black bars are bonds on individual sites; red bands are visits to the test bead, in which the reader rebinds several sites before leaving.](figures/cal-bead-method.png){#fig:beadmethod width=100%}

**Is the reference trustworthy?** Two checks (figure below). The batched reference agrees with the CPU engine (above). And a bead's residence is close to a single exponential (coefficient of variation 1.01–1.08 for full, partly and singly marked beads), so one rate per bead loses little: a 1 kb bead can stand in for its five sites with one release rate.

![**The reference is the engine, and a bead acts as one rate.** (a) Batched reference over the CPU engine on the 12-nucleosome HP1α arrays (hazard 1.0) for residence (± SE), association and bonds per episode; grey band ±5%. (b–d) Survival of bead visits for three interior states against a single exponential with the same mean.](figures/cal-bead-reference.png){#fig:beadreference width=100%}

**Four ways to set the rates (HP1-like reader, all 243 patterns, h = 0.8, 16 replicas each).** Scored by log RMSE of residence: a count-class **lookup table** (21 classes, 0.050, in sample), **Markov lumping** of a fitted site-to-site rebinding kernel (0.051, one kernel for all patterns), a cross-validated **regression surrogate** (0.067, out of sample) and the engine's **mean-field sum rule** fitted on the two homogeneous beads (0.151). Findings: (i) the number of marked sites sets the rates; their arrangement inside the bead changes residence by only about 6% (two marks adjacent against four apart), so a count-class table is enough for one mark. (ii) The sum rule underestimates residence for partly and fully marked beads by up to 16% and arrival on unmodified beads by about 2×: rebinding and arrival are not linear in summed affinity. (iii) Bead residence is close to exponential (coefficient of variation 1.01–1.08), so lumping a bead to one rate is justified. Through a bead lattice, all four methods reproduce the reference's HP1α residence-versus-density curve on 12-nucleosome arrays within 6–8% (log RMSE), and the measured Kilic et al. ratios within 6–13%; the reference itself is within 13% of the measurement.

![**Calibrated 1 kb beads against the nucleosome-resolution reference and HP1α data.** Left: residence on a 12-nucleosome array relative to the mononucleosome, against H3K9me3 fraction: Kilic et al. 2015 (squares), the 200 bp reference (black) and the four 1 kb calibrations (dashed). Right: association relative to the fully methylated array. Run 2026-12-06 (CPU), hazard 0.8.](figures/cal-bead-kilic.png){#fig:beadkilic width=100%}

![**Bead-level rates against the number of H3K9me3 sites** (other sites unmodified). Grey: range of the reference over arrangements of the same count.](figures/cal-bead-counts.png){#fig:beadcounts width=100%}

**Held-out tests.** A table that is fitted and scored on the same runs proves little, so the tables were tested on data they were not fitted to (held-out figure below).

- *New arrangements.* For each factor, every count class was run in eight random arrangements; the table was fitted on four and used to predict the other four (different site positions, different replicas). Residence is predicted to log RMSE 0.048 (HP1-like reader), 0.063 (Sox2-like TF) and 0.026 (p300), at or below the statistical noise of the comparison (0.077, 0.066, 0.033). Without the table, the engine's per-site rule misses by 0.35, 0.39 and 0.16. Arrival is predicted to 0.14, 0.12 and 0.04 against noise of 0.08, 0.08 and 0.05 (rule: 0.32, 0.34, 0.18): for the two factors with near-inert site kinds, arrival depends somewhat on the surroundings beyond the count, mostly at beads with one or no strong site.
- *An independent second run.* The HP1 table was measured twice, in runs with different seeds, flanks and designs (all 243 patterns × 16 replicas; count classes × 8 arrangements × 8 replicas). The residences agree to log RMSE 0.050 over 20 classes, within their error bars.
- *Real data.* Through a lattice of beads, all four methods reproduce the HP1α residence-versus-density measurements of Kilic et al. 2015 within 6–13% (Kilic figure below), as close as the nucleosome-resolution reference itself (13%).

![**Held-out tests of the bead tables.** Columns 1–3: for each factor, the table fitted on half of the arrangements predicts the other half (coloured, ± SE both axes) for residence (top) and arrival from bulk (bottom), each relative to the top class; red: the engine's per-site rule without a table. Right: the HP1-like reader's bead residence measured in two independent runs.](figures/cal-bead-heldout.png){#fig:beadheldout width=100%}

**Controls.** *Arrangement.* For a fixed count, moving the marked sites together or apart changes residence by at most 6% of the class mean, about two standard errors (arrangement figure below); a count-class table therefore suffices for these factors. *Association hazard.* The factors grow with the hazard h, because a faster binder rebinds more often before it leaves the bead (hazard figure below): at h = 0.2 they stay within about 20% of 1, at h = 3.2 they reach 3–3.5 for sparse beads. A table is therefore valid for the hazard it was measured at. For the HP1-like reader h = 0.8 is the value fitted to Kilic et al.'s density dependence; for the Sox2-like TF and p300 the same h was used, which is an assumption until their own rebinding data are fitted.

![**Arrangement inside the bead (HP1-like reader).** Bead residence for every arrangement of two (left) or three (right) H3K9me3 sites among unmodified sites, grouped by the span of the marked sites; mean ± SE; dashed: the single count-class value.](figures/cal-bead-arrangement.png){#fig:beadarrangement width=85%}

![**How the table depends on the association hazard.** Release (filled) and capture (open) factors for every count class at h = 0.2, 0.8 and 3.2, against the bead's summed affinity relative to the top class.](figures/cal-bead-sensitivity.png){#fig:beadsensitivity width=100%}

**Mark spreading.** In the reference, a nucleosome's spreading input is weighted by its contact probability with each marked nucleosome: 0.99 for the next one, 0.43 two away, 0.30 three away, 0.22 four away (contact radius 1.5 bond lengths). The engine's bead rule gives every other site of the bead, and every site of the two neighbouring beads, 1/K = 0.2. Within the bead neighbourhood this makes spreading about 1.7× too slow (domain growth from a nucleation bead, coarse_1kb H3K9me3 rates). Multiplying the rule by one factor s = 1.72 (fitted on a fully marked bead) reproduces the reference's growth. Per site, the relative error of the donor count is 0.48 for the current rule, 0.22 with the factor and 0.18 for a count-class table; the contact kernel truncated to the bead and its neighbours (positions kept) grows more slowly than the reference, because it drops pairs up to nine nucleosomes apart in beads two apart. Contacts beyond the neighbouring beads are 3D bead-bead contacts in the 1 kb model and are not part of this rule.

![**Mark spreading inside beads.** Left: reference contact probability against nucleosome separation and the engine's flat 1/K weight. Middle: domain growth from a permanent nucleation bead for the reference kernel (|i−j| ≤ 9) and three bead rules. Right: final marking profile.](figures/cal-bead-spreading.png){#fig:beadspread width=100%}

**Factor parameters.** The relative affinities and release factors per site kind come from the literature where it exists (`tools/calibration/bead-interior/species.py`):

| Factor | Site kinds (affinity, release) | Source |
| --- | --- | --- |
| HP1-like reader | H3K9me3 (1, 1); unmodified (0.05, ×1.6); no nucleosome (0) | Kilic et al. 2015: unmodified arrays bind rarely and release 0.13/0.08 s faster |
| Sox2-like TF | nucleosome-free (1, 1); unmodified nucleosome (0.1, 1); H3K9me3 nucleosome (0.01, 1) | Chen et al. 2014 (residence); Li et al. 2019 (Sox2 binds nucleosomal motifs); Soufi et al. 2012 (H3K9me3 domains resist binding). The 0.1 factors are assumed magnitudes |
| p300 | H3K27ac (1, 1); unmodified (0.5, 1) | Ferrie et al. 2023 (recruited mainly by TFs); the twofold bromodomain preference is assumed |

**In the engine.** `bead_rate_table` takes a list of site kinds and one capture and one release factor per count class; `coarse_1kb` carries the tables for all three factors (HP1 from the 243-pattern run, the others from the class runs) and the spreading factor 1.72. The tables are 1 at the top class and grow to about 1.9 for sparse beads at h = 0.8: a reader leaving a sparsely bound bead rarely finds another site in it, so the bead holds it for a shorter time and, per unit of summed affinity, catches it more often than the per-site rule assumes.

**Scope and what is not yet shown.** Reduced units: the absolute rates come from the clock (this section) and the measured residence times. The reference uses the HP1α study's mechanics; arrival from bulk depends on its confinement. Not yet calibrated: several factors competing inside one bead, nucleosome turnover during a visit, attraction weights and remodeler sharing; the Sox2 and p300 hazards and their nucleosome and mark factors need their own data. The figures are drawn from run data by `paper_figures.py`, `plots.py` and `spreading_analysis.py`, not by `make_figures.py`.

### Free proteins as a pool, and condensates (2026-12-07 to 12-09)

**[Preliminary]** 2 to 4 seeds of 200 to 400 time units per combination, and the lowest capture rate was still drifting at 200. The factors 0.39 and 0.6 below are working values until the comparison is repeated with 8 seeds and measured relaxation times.

**Why not diffuse every protein explicitly.** In real units (KB1_CLOCK, preliminary) a free protein with D ≈ 3 µm²/s covers the 2 Mb region (radius ≈ 250 nm) in about 3 ms, roughly one model time unit, while residence times are seconds, thousands of units. Free molecules are therefore well mixed long before anything else happens. Giving them their real diffusion would need a time step about five times smaller for the whole model, because at the real speed a protein moves about one capture distance per step, and almost all of that work would go into molecules crossing empty space. Keeping them slow instead makes them find their targets about 30 times too slowly.

**The pool.** With `pool: "reservoir"` a free molecule is not a particle: it is parked and counted. Every site captures from the pool with hazard n_free × (site hazard) × g V_capture / V, the well-mixed limit of the explicit capture rule. Here V_capture is the sphere within which an explicit particle captures, and V is the confinement volume. A captured molecule becomes an explicit particle next to its site and stays explicit while it has any bond, so bridging, protein–protein recruitment and clusters still happen in 3D. Bound partners recruit from the pool in the same way. g corrects for the depletion of free explicit molecules within capture range of chromatin, which they cannot overlap. It was measured directly by counting free explicit particles at capture range: g = 0.39 (`measure_depletion.py`).

**Test against explicit diffusion** (figure below; a 300 kb piece of the 1 kb model with a 100 kb H3K9me3 block, 3 seeds × 300 units each). Explicit diffusion was run at D = 0.5 (the model value), 1.5 and 5, the fastest that is stable with dt = 0.001. Without g the pool binds too much (Sox2-like TF 7.6 bound versus 3.6). With g it matches explicit diffusion at D = 5: 3.4 ± 0.3 versus 3.6 ± 0.1 for the TF, and 34.0 ± 0.4 versus 32.3 ± 0.3 for the HP1-like reader (+5%). Engagement times match within their errors. It runs at the model's normal step, 3.4× faster than explicit D = 5 for HP1 and 2.9× for the TF.

![**Free proteins as a well-mixed pool versus explicit diffusion.** Readers bound at steady state, engagement time (from leaving the free state to returning to it, rebinding included) and CPU time, for the HP1-like reader (top) and the Sox2-like TF (bottom); mean ± SE over 3 seeds. Dashed: explicit diffusion at D = 5.](figures/cal-pool-compare.png){#fig:poolcompare width=100%}

**Condensates need a hybrid.** A pool assumes the free concentration is the same everywhere, but a condensate is exactly where it is not. In a pure pool, free molecules never meet each other, so no cluster can nucleate away from chromatin (figure below, right, orange). `pool: "hybrid"` adds two things:

- A molecule that loses its last bond stays explicit while it is within `pool_release_distance` of any bonded protein, so it can rebind inside the condensate.
- Two free pool molecules pair at the well-mixed encounter rate (on_rate × V_interaction / V per pair) and become an explicit bonded pair, so clusters can nucleate in solution.

The release distance was calibrated against explicit diffusion at D = 5. The test used 80 HP1-like readers, either anchored on the H3K9me3 block or with chromatin binding switched off. Erasing the mark at t = 150 released the readers, and they reassembled into free clusters.

| 80 readers | explicit D 0.5 | explicit D 5 | hybrid, release 1.0 | hybrid, release 0.6 | hybrid, release 0.3 | pool |
| --- | --- | --- | --- | --- | --- | --- |
| seeded: largest cluster | 4.6 | 5.2 | 5.1 | 5.3 | 5.1 | 5.2 |
| seeded: readers in block | 55 | 64 | 71 | 68 | 67 | 68 |
| after erasing: protein bonds | 34 | 37 | 46 | 44 | 42 | 23 |
| solution: largest cluster | 7.8 | 10.8 | 18.2 | 11.6 | 13.6 | 1 |
| solution: protein bonds | 32 | 39 | 51 | 45 | 46 | 0 |

The default release distance is 0.6. With it, the anchored condensate matches explicit diffusion within 5–10%, and clusters in solution are within 10% in size. Protein–protein bonds in free clusters are 15–20% higher. Explicit diffusion itself is still rising with D between 0.5 and 5 (32 → 39 bonds), so the infinitely fast limit that the pool represents is expected somewhat above the D = 5 value. The hybrid runs at the model's normal step, about 4× faster than explicit D = 5.

![**Condensate formation, and what happens when the anchor mark is erased** (80 HP1-like readers, 3 seeds; band: SE; 5-unit running mean). Left: anchored on the H3K9me3 block; after the mark is erased at t = 150 the readers leave chromatin and reassemble as free clusters. Right: chromatin binding off, so clusters must nucleate in solution; the pure pool cannot, the hybrid can.](figures/cal-pool-condensate.png){#fig:poolcondensate width=100%}

**Do the pool calibrations hold in other combinations?** (2026-12-09/10; `factorial.py`). The depletion factor and the release distance were measured with one reader on one mark block. They were then tested on all combinations of three further factors, with 2 seeds and 200 units each, against explicit diffusion at D = 5:

- species set: HP1 alone (homotypic bridging); activator with p300 (heterotypic recruitment); all three, competing for chromatin;
- amount: 0.5×, 1× and 2× the default counts;
- mark layout: one 100-bead H3K9me3 block, or five scattered 20-bead domains.

HP1 binding, clusters and HP1–HP1 pairs stayed within 10% in every combination. Activator–p300 pairs, however, were 40–55% too frequent. Most activators are free, so these pairs form in solution through pool–pool pairing, which had no crowding correction. Explicit molecules also repel each other. With all binding off, pairs of free molecules within interaction range are 0.40–0.48 of the uniform expectation for every species pair, close to the chromatin capture factor (`measure_pair_depletion.py`, 3 seeds). Pool–pool pairing is therefore now scaled by the geometric mean of the two species' capture factors.

With that correction, activator–p300 pairs are within 6% of explicit diffusion. 56 of 69 observables are within 10%, with a mean deviation of 6%. HP1 clusters nucleating in solution now match explicit diffusion in size and bond count (11.6 against 10.8 molecules; 38.9 against 38.8 bonds). The largest remaining deviation is bound p300, which runs 10–27% high in some combinations. These counts are small (2.5–6 molecules), and p300 binds mostly through activators on chromatin. The pool runs 4–5× faster than explicit diffusion in every combination.

![**The protein pool across combinations of factors.** For every combination of species set, amount and mark layout, each observable of the hybrid pool divided by its explicit-diffusion value (D = 5). Open: before pool–pool pairing was corrected for crowding. Filled: after (± SE over 2 seeds). Grey band: ±10%.](figures/cal-pool-factorial.png){#fig:poolfactorial width=100%}

**All tests together** (2026-12-12). A further 96 runs varied the capture rate (×0.4, ×1, ×4), how long protein–protein bonds last (×1, ×3) and whether marks are frozen or live (written and spread). The lowest capture rate was still drifting after 200 units, so it was repeated with 4 seeds of 400 units. Across all rounds there are 202 observables (figure below). The pool is within 10% of explicit diffusion for 81% of the first round, 69% of the second and 75% of the low-capture repeat, with median ratios of 1.05, 1.02 and 1.07. The worst cases are small counts, up to about 35% off.

![**Every protein-pool test in one picture.** Left: each observable of every combination, hybrid pool against explicit diffusion (± SE over seeds); band ±10%. Right: distribution of the ratio in each round.](figures/cal-pool-parity.png){#fig:poolparity width=100%}

**Limits.** Molecules in the explicit halo still diffuse at the model's D. The pool is one well-mixed compartment for the whole confinement, so a nucleus with several compartments would need one pool per compartment, or a coarse concentration field. Free pool molecules form pairs, but not larger complexes, until they become explicit.

### Mark-dependent chromatin contacts: a thermodynamic calibration (2026-12-07 to 12-09)

**[Preliminary]** throughout this subsection: relaxation times were not measured, the strongest attraction was not stationary, and each layout has few replicas. The 200 bp reference chain used here has since been found too stiff (2026-12-25) and is being replaced, so these fits will be redone at research grade against the new reference.

**What is calibrated.** In the 1 kb model two beads attract with a well whose depth depends on their H3K9me3 counts a and b (0–5 of their five nucleosomes): E[a,b] = ε₁ (ab/25)^γ, and the engine's current rule is ε₁ = 0.5, γ = 1. The question is which rule gives the 1 kb chain the same mark-dependent contacts as a chain with one bead per nucleosome, where the attraction acts between individual H3K9me3 nucleosomes.

**Why free energies.** Contacts depend on separation along the chain, on confinement and on the layout of marks, so raw contact counts cannot be compared between models. Instead, for each count pair (a,b), the contact free energy is ΔF(a,b) = −ln[Σ P_ab(s) / Σ P₀₀(s)], summed over separations s = 3–60 beads. Here P₀₀(s) is the contact probability of unmarked pairs in the same model. Each model is referenced to its own unmarked chain, so polymer differences between the two resolutions cancel and only the mark-dependent part is compared. Errors come from a jackknife over replicas.

**Reference** (code in `tools/calibration/contacts/`; GPU, 5.4 h). 48 chains of 2,000 nucleosomes (400 kb) in confinement at the nucleosome-model density, with nucleosome–nucleosome attraction ε_nuc = 0.4, 0.8 and 1.2 kT between H3K9me3 nucleosomes. Half of the chains carry training layouts (20 kb blocks with uniform counts 0–5), and half carry held-out layouts (hetero domains, counts 3–5, alternating with eu stretches, counts 0–1, each 5–60 kb). Contacts are counted at 32 nm between bead centres of mass, after both chains have been read at 1 kb.

**Fit.** The 1 kb chain was run on the same layouts for a grid of rules in one GPU batch, and the rule that minimises χ² against the reference was chosen; then every chosen rule was run again on fresh seeds and scored on both the fit layouts and the held-out layouts (figure below).

**Results.**

- At 0.4 kT, the engine rule already matches: χ²/n is 0.4 on the fit layouts and 0.8 on the held-out layouts, with no change needed.
- At 0.8 and 1.2 kT, the reference shows something attraction alone cannot give. Contacts between marked and unmarked chromatin are depleted by 0.4–1.6 kT, because heterochromatin compacts and pushes unmarked chromatin out. A purely attractive 1 kb well cannot make any pair repel, so it fails (engine rule χ²/n of 4–54).
- Adding a marked–unmarked repulsion of 0.5 kT, with weight p + q − pq where p = f_H(i)f_U(j) and q = f_U(i)f_H(j), fixes most of this:

| ε_nuc | fitted ε₁ | χ²/n fit layouts | χ²/n held out | engine rule (fit / held out) |
| --- | --- | --- | --- | --- |
| 0.8 | 0.49 | 1.3 | 3.1 | 4.3 / 4.8 |
| 1.2 | 1.06 | 1.4 | 13 | 19 / 54 |

![**Mark-dependent contact free energies, 1 kb model against the nucleosome-resolution reference.** Top: ΔF for every H3K9me3 count pair on layouts not used in the fit, for the engine rule (red) and the fitted rule with a marked–unmarked repulsion (blue); dashed: equality. Bottom: χ²/n for the engine rule, the attraction-only refit and the rule with repulsion, on the fit and held-out layouts.](figures/cal-contacts.png){#fig:contacts width=100%}

**What this means.** For weak attraction the 1 kb model needs no change. For stronger attraction, a marked–unmarked repulsion is needed. Its size, 0.5 kT for a fully marked bead next to an unmarked one, is the same at 0.8 and at 1.2 kT. At 1.2 kT the held-out layouts are still off: in the reference, the strongest marked pairs are 1.3 kT and the 1 kb model gives 0.7 kT. The reference replicas at 1.2 kT also vary a lot between themselves (mean contacts 9.9–16.2 per bead), which suggests they have not equilibrated. Before this rule goes into `coarse_1kb`, the 1.2 kT reference needs longer runs, and ε_nuc must be tied to measured HP1-mediated compaction.

**Does the contact rule hold for other combinations?** (2026-12-09/10; `validate_combos.py`; GPU reference 7.5 h.) A second reference crossed three factors:

- attraction depths the fit never used (0.6 and 1.0 kT);
- three new mark layouts: every bead an independent count ("scattered"), domains of 100–300 kb ("large"), and weak heterochromatin with counts of 1–2 ("sparse");
- the 1.2 kT replicas run on from their final state. Their contacts had still been rising by 8% between halves; now the halves differ by 3%.

At each depth three rules were scored on each layout:

- the engine rule;
- the rule predicted beforehand by interpolating the earlier fits;
- a refit on this reference's block layouts.

**Results** (figure below; χ²/n, where 1 means agreement within error):

- *0.6 kT:* every rule agrees on every layout (χ²/n 0.1–2.2). The refit is best overall (0.2–1.3).
- *1.0 kT:* the engine rule fails on large domains (14.6) and is weak on scattered marks (4.5). The predicted rule fixes the large domains (1.3), but it is worse on sparse marks (3.9). The refit (ε₁ 1.0, repulsion 0.5) does well on blocks, scattered and sparse marks (1.4–3.0) but less well on large domains (6.2). No single pairwise rule fits every layout at this depth.
- *1.2 kT, now equilibrated:* the held-out domains, previously χ²/n 13, give 6.1 with the rule fitted before. With a refit (ε₁ 1.3, repulsion 0.75) they give 1.8. That refit sits at the edge of the ε₁ grid, so the best ε₁ may be slightly larger.

![**Does the 1 kb contact rule carry over to other attraction strengths and mark layouts?** Left three panels: χ²/n of each rule against the nucleosome-resolution reference for each layout. Only the blocks were used for the refit; the other layouts are held out. Above each panel: change in contacts between the two production halves (equilibration). Right: the best rule against the nucleosome attraction (0.4 and 0.8 kT from the first fit).](figures/cal-contacts-combos.png){#fig:contactscombos width=100%}

**Is the contact really pairwise?** (2026-12-12; `segments.py`, `environment.py`; GPU, about 7 h.) The 1 kb rule assumes that two beads interact in a way that depends only on their own marks. Two tests check this directly.

*Isolated segments.* Two or three separate 1 kb segments, each a chain of five nucleosomes, were put alone in a small sphere, about 97,000 pair systems and 120,000 triplet systems. The same was done with 1 kb beads. This removes the chain and the surroundings.

- Pairs are weak. Two fully marked segments attract by 0.13 ± 0.03, 0.25 ± 0.04 and 0.43 ± 0.04 kT at ε_nuc = 0.4, 0.8 and 1.2 kT.
- The 1 kb rule fitted in dense chromatin gives 0.04, 0.08 and 0.25 kT for the same isolated pair, so it is too weak in dilute conditions. The rule fitted in dense chromatin is therefore an effective one, and should not be read as the bare interaction of two 1 kb segments.
- Three bodies: at 0.4 and 0.8 kT the triplet free energy equals the sum of its pairs (mean difference 0.03 ± 0.03 and 0.00 ± 0.03 kT). At 1.2 kT triplets are 0.16 ± 0.03 kT more stable than the sum, and 0.37 ± 0.10 kT for three fully marked segments. The 1 kb beads, which interact only in pairs, show a difference of −0.04 to −0.11 kT by the same measure, so part of this comes from how contacts are counted, not from a true three-body force.

![**Isolated 1 kb segments at nucleosome resolution.** a: pair free energy against the 1 kb model for every count pair. b: marks clustered, spread or random inside the bead; the counts matter much more than the arrangement. c, d: triplet free energy against the sum of its three pairs, and the difference.](figures/cal-pairwise-segments.png){#fig:segments width=100%}

*Inside dense chromatin.* In the 400 kb reference, a pair's contact free energy depends on the marks around it. At 1.2 kT two marked beads gain 1.0 kT in mixed surroundings and 1.6 kT inside a marked domain. A marked–unmarked pair costs from 0.4 to 0.9 kT. The 1 kb model shows the same trends, because domains compact in it too, but usually at a smaller size: about half to three quarters for marked pairs, and between almost nothing and three quarters for marked–unmarked pairs.

![**A pair's contact free energy depends on its surroundings.** Black: nucleosome-resolution reference. Blue: 1 kb model with the fitted rule.](figures/cal-pairwise-environment.png){#fig:environment width=100%}

So the pair rule is not failing because of a large three-body force. Isolated interactions are close to additive. The missing part appears only in dense chromatin, where many weak contacts act together.

**Does the rule hold at other densities?** (2026-12-13; references at half and double the nucleosome concentration, 9.6 h GPU.) Entries are the rms error in kT of the rule predicted from the original fit, with the engine rule in brackets:

| ε_nuc, density | blocks | scattered | large domains | alternating domains |
| --- | --- | --- | --- | --- |
| 0.4, half | 0.42 (0.22) | 0.08 (0.05) | 0.27 (0.17) | 0.22 (0.49) |
| 0.4, double | 0.58 (0.72) | 0.09 (0.05) | 0.20 (0.27) | 0.19 (0.08) |
| 0.8, half | 0.25 (0.40) | 0.07 (0.08) | 0.46 (0.67) | 0.29 (0.62) |
| 0.8, double | 0.65 (0.65) | 0.09 (0.10) | 0.41 (0.42) | 0.25 (0.47) |

The predicted rule stays within a few tenths of a kT for most layouts, but not within the statistical error for domains (χ²/n 2–15). A refit at each density asks for more marked–unmarked repulsion at double density (0.4 kT: 0.25 → 0.75). At 0.8 kT and double density the refit ends in a corner of the grid (ε₁ 0.25, repulsion 1.0) and fails badly on domains, so it should not be used. The rule is therefore tied to the density it was fitted at. Which of the three rules scores best also depends on the contact cutoff: the same rule wins at all three cutoffs in only 12 of the 26 combinations of attraction, density and layout. Small differences between the rules should not be over-read.

**Absolute contacts do not match, only relative ones (finding of 2026-12-13; explained on 2026-12-25, next subsection).** The calibration compares each model with its own unmarked chain. The figure below compares raw contact probabilities. The 1 kb chain has about 3–4 times more contacts than the reference at 3–5 kb, and roughly 2–10 times fewer beyond about 50 kb. The fitted rule therefore gives the effect of the marks on contacts, not a Hi-C map in absolute terms. Contact probabilities from the 1 kb model should not be compared with data until the two chains' unmarked contact curves have been matched.

![**Raw contact maps, reference against the 1 kb model, at 1.0 kT.** Upper triangles: nucleosome-resolution reference. Lower triangles: 1 kb model with the refitted rule. One replica per layout. Right: contact probability against separation on the held-out layouts.](figures/cal-contacts-maps-1.0.png){#fig:contactmaps width=100%}

### Why raw contacts differed, and a reference chain that matches (2026-12-25)

::: {.box}
**Status: preliminary.** The runs in this subsection are short: 0.1–0.3 million steps of burn-in and 0.8 million of production, 8 chains per model. Measured afterwards, the slowest relaxation of the 1 kb chain in this sphere takes 0.6 million steps, and the 200 bp chain is several times slower per step. The standard in `docs/RESEARCH_GRADE.md` asks for 5 relaxation times of burn-in and 10 of production. By that standard only separations up to a few kb are covered. The causes below are large effects, checked in several ways, and do not depend on the run length. The ratios beyond about 20 kb are preliminary and will be replaced by the production runs specified at the end.
:::

**Three causes.** Everything on the reference side of the calibrations above was run on a 200 bp chain with the repository's `nucleosome_unit` mechanics. That chain and the 1 kb chain did not describe the same polymer, and they were not run in the same volume.

1. *The old reference chain is too stiff.* Its bending stiffness (persistence 2 bonds of 11 nm) was kept because a flexible chain could not match the shape of the single-nucleosome MSD curve (second clock, above). The price is its size: 1 kb of that chain spans 37 nm, and 5 kb spans 95 nm. In the 1 kb chain, whose size comes from the Fbn2 fit, the same stretches span 22 nm and 57 nm. Per kb, the mean-square size is 1,800 nm² against 650 nm² at 5 kb (panel a below). About five beads fit within 32 nm of a bead at this density. In the 1 kb chain 3.8 of them are the bead's own neighbours within 5 kb along the chain. In the stiff reference only 1.1 are, and beads from far along the chain fill the rest (panel d). That is exactly the mismatch reported above: several times more short-range contacts in the 1 kb chain, several times fewer long-range ones.
2. *The 1 kb chain was more dilute.* The calibration ran it at its own packing, 0.3 beads per unit³, which is 0.26 mM nucleosomes. The reference was run at 0.34 mM. The 1 kb chain therefore had 32% more volume.
3. *The 1 kb chain's wall is soft.* Its confinement (Jusuf et al. 2026: a wall force of 1 kT per bead diameter) lets a 400 kb chain spill: 17% of the beads sit outside the nominal radius and the chain fills 1.16 times the nominal volume. The reference's wall holds its chain inside. This lowers the 1 kb chain's long-range contacts further. It is a property of small test systems; the spill is a fixed distance, so it matters less in a large sphere.

**Independent distance data side with the 1 kb chain.** The 1 kb chain's size is fitted to the Fbn2 pair (0.42 µm² at 515 kb in cohesin-depleted cells, about 820 nm² per kb; Gabriele et al. 2022). A second measurement was not used in any fit: Mach et al. 2022 (Nat. Genet., [doi:10.1038/s41588-022-01232-7](https://doi.org/10.1038/s41588-022-01232-7), read through PubMed) report a mean distance of about 290 nm for a pair 150 kb apart in mouse ES cells when it is not held by cohesin, including a localization error of about 130 nm. A chain with 785 nm² per kb predicts about 320 nm before any localization error. The stiff reference, extrapolated as a free chain with its own stiffness, predicts about 550 nm. **[Unverified]** against the paper's own tables in this session; the numbers are from the abstract and main text.

**A new 200 bp reference** (`tools/calibration/contacts/chain_params.py`, `FINE`; the old chain stays as `FINE_LEGACY`). The chain keeps the 11 nm bond, the soft core and the time step, and changes three things:

- no bending stiffness;
- a **zigzag** term of 3 kT that folds each nucleosome back towards its second neighbour, written as a negative bending constant, U = −3 (1 − cos θ) kT. Second neighbours end up 13 nm apart, next neighbours 12 nm. A zigzag with straight linkers is what cryo-electron tomography finds inside cells and in reconstituted fibres (Hou et al. 2023, Nat. Commun., [doi:10.1038/s41467-023-42072-1](https://doi.org/10.1038/s41467-023-42072-1); Song et al. 2014, Science, [doi:10.1126/science.1251413](https://doi.org/10.1126/science.1251413); both read through PubMed);
- a weak **baseline attraction** of 0.4 kT between all nucleosomes at least three apart, with the same well shape as the mark attraction. It is about half the depth at which attraction would cancel the soft core's repulsion (0.89 kT).

The two numbers were chosen so that this chain, read at 1 kb, has the size of the 1 kb chain: 19, 32, 42, 58, 85 and 113 nm at 1, 2, 3, 5, 10 and 20 kb, against 22, 33, 42, 57, 84 and 117 nm. From 2 to 20 kb they agree within 4%. Both parameters are **tuned** to the 1 kb chain, not measured. Two things are not matched. The first kb is more compact (19 against 22 nm). And nucleosomes sit closer than in cells: the median distance to the nearest nucleosome is 8.7 nm, against about 12 nm in the tomograms, because the soft core lets nucleosomes overlap.

**Same volume, same wall.** `scan_contacts.py` now runs the 1 kb chain at the reference's nucleosome concentration and behind the reference's wall (the same stiffness per nm²; `COARSE_WALLED`). `--density 0.3 --wall native` reproduces the earlier runs. The engine's 1 kb model is unchanged.

**Result** (unmarked chains, 400 kb, 0.34 mM, contacts within 32 nm; 1 kb contacts divided by reference contacts; errors are standard errors over 8 chains per model):

| Separation | Before: stiff reference, own wall | Zigzag reference, own wall | Zigzag reference, same wall |
| --- | --- | --- | --- |
| 2 kb | 5.1 | 0.83 | 0.85 |
| 3 kb | 4.0 | 1.17 | 1.26 |
| 4–5 kb | 2.7 | 1.22 | 1.37 |
| 6–10 kb | 1.5 | 1.03 | 1.24 |
| 11–20 kb | 0.71 ± 0.05 | 0.79 ± 0.05 | 1.06 ± 0.05 |
| 21–50 kb | 0.39 ± 0.04 | 0.55 ± 0.07 | 0.82 ± 0.10 |
| 51–100 kb | 0.35 ± 0.05 | 0.68 ± 0.17 | 1.00 ± 0.24 |
| 101–200 kb | 0.30 ± 0.06 | 0.53 ± 0.13 | 0.89 ± 0.20 |

The mismatch of 5 times too many short-range contacts and 3 times too few long-range ones is reduced to a band of 0.8–1.4 at every separation. At contact distances of 43 and 64 nm the band is 0.8–1.2. The new reference accounts for the short-range part, and the wall and density for the long-range part. What remains at 3–10 kb (the 1 kb chain has 25–35% more contacts at 32 nm) is the difference between one bead and five nucleosomes at distances close to the bead's own size.

![**Why raw contacts differed, and the new reference (preliminary short runs).** (a) Mean-square size per kb of the 1 kb chain, the zigzag reference and the stiff reference used before; dotted line: the Fbn2 pair. (b) Contact probability within 32 nm against separation; diamonds: Micro-C in mouse ES cells (Hsieh et al. 2020), shape only, set equal to the zigzag reference at 10 kb. (c) 1 kb contacts divided by reference contacts for the three columns of the table; grey band: within a factor 1.4. (d) Beads within 32 nm of a bead: the bead's own neighbours up to 5 kb (dark) and the rest (light). (e) Density of beads at least 100 kb away along the chain, against distance from a bead. (f) Distance between nucleosomes inside the two 200 bp chains. Data: `docs/paper/data/contacts-polymer-match.json`, written by `polymer_match.py`; drawn by `polymer_match_figure.py`.](figures/cal-contacts-polymer.png){#fig:contactpolymer width=100%}

**Against Micro-C.** The decay of contacts with separation in mouse ES cells (Hsieh et al. 2020, 1 kb bins, from the Sox2 reference data) was not used to build the reference. Set equal at 10 kb, the zigzag reference lies within 25% of the measured decay from 4 to 30 kb, and has 1.4 and 1.9 times too many contacts at 3 and 2 kb. The 1 kb chain has 1.5–1.8 times too many contacts from 2 to 5 kb and 0.8–0.9 times the measured contacts from 15 to 50 kb. Beyond about 30 kb both chains meet the wall of the 400 kb sphere, so nothing is read from that range. These are bare chains without cohesin: real contact maps are shallower than any bare chain from about 5 kb on, and that part belongs to loop extrusion, not to the chain.

**A limit of the soft core, found on the way.** The soft core is bounded: two nucleosomes on top of each other cost 4 kT. The attraction well is wider than the core. Once the volume integral of the pair energy is negative, piling particles on top of each other lowers the energy without limit, and attracting nucleosomes collapse into a point. For these well shapes that happens above a total depth of 1.26 kT for the 200 bp chains and 0.89 kT for the 1 kb chain (`chain_params.collapse_depth`). On the new chain a test at 1.6 kT collapsed at once (62 marked neighbours within one well radius, against 7 at 1.2 kT). `run_reference.py` now refuses such depths. On the zigzag chain a mark adds to the baseline, so the mark depths are 0.2, 0.4 and 0.8 kT (0.6, 0.8 and 1.2 kT in total). This also explains an open point above: the old reference at 1.2 kT sat 5% below its collapse depth, and its chains differed strongly from each other (9.9–16.2 contacts per bead). Two consequences reach beyond this calibration. Earlier fits that gave the 1 kb chain an ε₁ above 0.89 kT (1.06 at a nucleosome attraction of 1.2 kT) were inside the 1 kb chain's own collapse range, so the fit grid now stops at 0.8 kT. And the engine has the same limit for the sum of all attractions that act between two beads. It now reports any configuration above it (Section 2, `chromatin_studio/stability.py`); no value was changed. Results in this paper that used wells above the limit: the fits just named (ε₁ 1.0, 1.06 and 1.3 against a limit of 0.89), and the three-sticky-domains test of Section 10 (0.6 kT at radius 2 against a limit of 0.38).

**How long the chains take to relax** (`relaxation.py`, which calls the shared `chromatin_studio.sampling`). The relaxation time τ(s) is the time at which the autocorrelation of the vector between two beads s kb apart has fallen to 1/e. For the 1 kb chain in the 400 kb sphere (8 chains, 8 million steps): 24,000 steps at 5 kb, 80,000 at 10 kb, 220,000 at 20 kb, 550,000 at 50 kb and 620,000 at 100 kb, then shorter again, because the sphere limits how far a pair can move apart. The number of contacts per bead settles much faster (about 9,000 steps) and showed no drift over ten blocks. The quick runs above therefore had about 1.5 of the slowest relaxation times in production. For the 200 bp zigzag chain a short check (4 chains of 200 kb, 2.4 million steps) resolves 59,000 steps at 2 kb and 225,000 at 5 kb, 9.4 times the 1 kb chain's value at 5 kb; at 10 and 20 kb the run is too short to resolve it (about 0.6 and at least 1.1 million steps). This agrees with the estimate from the two chains' step sizes (about 9 times more steps for the same motion), which puts the slowest relaxation of the 400 kb reference near 5.5 million steps. That value is an estimate until the production run below measures it.

**What is not done.** (i) Production runs to the research-grade standard for both chains and for the marked reference: specified in the next paragraph, to be run on the owner's PC. (ii) The engine's 200 bp presets (`nucleosome_unit` and the studies built on it) still use the stiff chain; the engine has no zigzag term. Whether they should change is a separate decision, because the 200 bp clock above was fitted with that stiffness. (iii) The bead-interior reference uses a third chain (bond 13 nm, persistence 0.5); its tables are being refitted on the zigzag chain.

**A first pass with marks (preliminary; a test of the pipeline, not a result).** The marked reference was run once on the new chain (8 chains per depth, 0.3 million steps of burn-in and 1 million of production, which is well under one relaxation time of that chain), and the 1 kb rule was fitted to it and scored on layouts not used in the fit (0.1 + 0.2 million steps). The grade of the reference is "preliminary" on every criterion, and at 0.8 kT its two halves differ by 3 standard errors: those chains were still compacting. The fit scores do not vary smoothly with the trial strength, so no fitted rule is reported. Two observations are large enough to note. On the held-out layouts, raw contacts of the 1 kb chain are within 0.7–1.4 of the reference up to 20 kb at 0.2 and 0.4 kT, for marked–marked, marked–unmarked and unmarked–unmarked pairs alike; before, they differed several-fold. At 0.8 kT marked–marked pairs in the 1 kb chain have only 0.4–0.6 times the reference's contacts, although the fit chose the strongest 1 kb attraction it is allowed (0.8 kT, just under the 1 kb chain's collapse depth). A fully marked 200 bp chain at that depth reached about 10 times the mean density within 63,000 steps and was still compacting. A mark attraction of 0.8 kT on top of the baseline is 95% of the collapse depth, and the top depth may have to come down; the production runs decide, through the agreement of halves and of two starts.

**Production runs (specified, not run).** `python tools/calibration/contacts/production.py --out <runs_dir>/contacts-research-grade --threads N` runs twelve cases in order of importance; a finished case is skipped and an interrupted one continues from its saved state. (1) The relaxation times of both unmarked chains (10 and 80 million steps, 8 chains each). All later lengths are set from them: 5.5 relaxation times of burn-in and 11 of production. (2) The unmarked comparison with 16 chains per model. (3) The same comparison from a swollen start (the starting walk reaches 1.3 times the sphere's radius and the wall pushes it in; the standard start is more compact than the relaxed chain), at half the time step and with a doubled chain (800 kb), 8 chains each, and the grade (`polymer_grade.py`). (4) The marked reference at 0.2, 0.4 and 0.8 kT with 16 chains per depth, twice from different starts, at twice the unmarked length because marked chains are slower, and its grade (`reference_compare.py`). (5) The fit of the 1 kb rule and its test on held-out layouts. With the estimated 200 bp relaxation time this is about 25 billion chain-steps of the 2,000-nucleosome chain. One such step took 0.15–0.4 ms of one core in the cloud runs here (the higher value with all cores busy), which gives 1,000–3,000 core-hours: 90–230 for parts 1 and 2, 200–600 for part 3 and 700–1,900 for part 4. The first two cases measure the relaxation time and the speed on the machine itself, and the estimate should be replaced by those numbers. Every case was run end to end at small size before the specification was sent. That dry run found two faults, now fixed: a compressed second start overflowed the neighbour list of the 200 bp chain (hence the swollen start, and a list with room for 20 times the mean density), and the relaxation measurement could not continue after an interruption.

**What carries over, and what does not.** The form of the rule holds over the whole range: an attraction that grows with the nucleosome attraction, plus a marked–unmarked repulsion of 0.5–0.75 kT. For attraction up to about 0.8 kT the rule transfers to new layouts within error. For stronger attraction it still gets every layout right to within a few tenths of a kT. The remaining misfit depends on the layout, mainly domain size, so it comes from many-body compaction that a pairwise well cannot represent. A domain-size-dependent term, or a 1 kb rule that depends on each bead's neighbourhood, is the next candidate. The engine should take the rule (ε₁, repulsion) from the nucleosome attraction it is meant to represent, read from the right panel. Until ε_nuc is tied to measured compaction, the engine keeps its current rule, which is the 0.4–0.6 kT end.

**Relevance to TF-directed condensates.** The same method applies to any bead state. A transcription factor or reader that bridges chromatin in a condensate gives an effective contact free energy between the beads it binds. That free energy can be measured in the nucleosome model with explicit proteins (with the hybrid pool above), and the 1 kb well then fitted to it in the same way.

## One locus end to end: Sox2 in mouse ES cells (2026-12-25)

::: {.box}
**Short version.** The pipeline from public data to a model-against-data report now exists for one real locus, and nothing in the model is fitted to that locus. A first short trial run (four replicas of 34 s) shows that the pipeline works; **it is preliminary and none of its numbers is a result**: it is too short, its extrusion is sped up, and the model's small sphere limits the distances it can produce. The study now grades every report as preliminary or converged against stated criteria, and a `production` scale built to meet them is defined but has not run. Separately, 139 engineered cell lines show that the engine's linear contact-to-activity rule fits clearly worse than a sigmoidal one.
:::

The earlier subsections calibrate one mechanism at a time. This one asks how the assembled 1 kb baseline does on a real locus when every parameter comes from somewhere else: the polymer and extrusion from the source model, lengths and times from the Fbn2 clock (21.3 nm and 3.40 ms per unit, preliminary and needs review), and the positions and directions of CTCF sites from ChIP-seq. Every comparison below is therefore a **prediction**. Details, provenance and licences: `docs/SOX2_LOCUS.md`, `references/sox2/README.md`, `references/zuin2022/README.md`.

**The locus.** mm10 chr3:33.65–35.65 Mb as 2,000 beads, the Sox2 start at bead 1000 and its control region (SCR) at beads 1105–1112. Of 32 CTCF peaks in the window, 22 carry a motif and become directional barriers; a peak's capture probability is 0.95 s/(s + 1), with s its signal over the genome-wide median. **[Assumption]** That rule has two numbers, neither varied yet. The model is the preset `sox2_locus_1kb` and the study `sox2_locus`.

**What the data turned out to be.** Checking each source changed how it can be used.

1. *Zuin et al. 2022 is not a Sox2-locus measurement.* It moves the SCR around a Sox2 promoter reporter in a neutral domain on chromosome 15. It constrains how transcription responds to contact probability (below), not the Sox2 window.
2. *The tracked label pairs of Alexander et al. 2019 carry a large offset.* With only 14 kb between the labels (their deletion line) the mean 3D distance is 253 nm; with 125 kb it is 339 nm. Localization error explains at most a fifth of that offset in mean square. The comparison therefore uses the mean square distance **above the deletion line**: 56,600 ± 12,100 nm² added by 111 kb. This subtraction is our reading, not the paper's.
3. *Read that way, two imaging studies agree.* The median 2D distance of Platania et al. 2024 (164 nm for 114 kb) corresponds to 58,200 nm² in 3D for a Gaussian coil. The raw numbers of the two studies differ by a factor 2.1.
4. *All five tracked lines relax on the same slow curve*, 15–22% of the plateau at 20 s and 60–65% at 1,000 s, including the 14 kb line. The slow part is therefore not the relaxation of the chromatin between the labels, and this data set constrains distances well and dynamics poorly.

**Preliminary trial run.** Four replicas with cohesin and four without, 10,000 time units each (34 s) on four cloud CPU cores, extrusion and unloading sped up 16 times together so that loops turn over within the run. This is the `pilot` scale; it shows that the pipeline works and what limits it, and no more. The numbers below are not results.

**What a result requires.** Each report carries the label of the project's sampling standard (`chromatin_studio/sampling.py`, version 1; the same function grades every study): `research_grade`, `preliminary` or `smoke`. For this study the relaxation time is the 1/e time of the autocorrelation of the label pairs' separation vectors at 120 to 125 kb, the largest separation compared. The standard asks for a burn-in of 5 and a sampled time of 10 such times per replica, 8 replicas, no drift between the halves of the sampled time and a split R-hat of at most 1.1 over nine recorded quantities, agreement between replicas from two kinds of starting state (the equilibrated walk, and the same walk compressed to 0.6 of its size), agreement of a case at half the time step, agreement of the bare chain with the 70,000-bead chain, and standard errors no larger than half of each acceptance window. Three conditions of this study are added and can only lower the label: extrusion at its physical speed, the baseline time step of 0.004, and a bare-chain mean square distance within 10% of the large chain. A criterion that cannot be assessed counts as not met. The trial run meets none of the 13 that apply to it: in it the pairs 120 to 125 kb apart still keep 60 to 85% of their separation vector after 16 s, and its sphere holds the 125 kb distance at 65% of the large chain's value. The `production` scale uses the compiled engine (on this model consistent with the reference engine: 16 replicas each, largest difference 1.2 standard errors), exact checkpoints, and the locus among inert filler beads in a sphere of 13,000 particles (`chromatin_studio/surroundings.py`), with the comparison limited to 125 kb. It needs 2 to 3 ms per step on one CPU core. Its relaxation time is not yet measured: extrapolating the law measured on a bare 2,000-bead chain between 5 and 20 kb gives 110 to 340 s at 125 kb, so each replica needs 1,700 to 5,100 s, 4 to 13 days on one core. A first stage of six replicas started on 2026-12-25 to measure it; no result exists yet.

| Check | Model | Reference | Result |
| --- | --- | --- | --- |
| Contact decay exponent, 5–50 kb | −1.50 ± 0.10 | −1.15 (Micro-C) | fails, too steep |
| Contact decay exponent, 50–500 kb | −0.43 ± 0.04 | −0.87 | fails, too flat |
| Decay shape, 2 kb–1 Mb (rms log₁₀ ratio) | 0.21 | at most 0.15 | fails |
| Distance-normalized map, Pearson r | 0.08 | at least 0.3 | fails, not yet a test |
| Insulation profile, Pearson r | 0.44 | at least 0.5 | fails, not yet a test |
| Sox2–SCR contact over expectation | 11.1 | 9.5 | passes, not yet a test |
| Mean square distance added by 111 kb | 35,000 ± 12,400 nm² | 56,600 ± 12,100 nm² | passes, at the low edge |
| Control pair against Sox2–SCR pair | 2.3 | 1.9, must exceed 1 | passes, not yet a test |
| Median 2D distance, Platania labels | 165 ± 20 nm | 164 nm | passes |

![**The Sox2 locus, model against data: preliminary trial run, not a result.** a: contact frequency against separation, each curve set to 1 at 10 kb. b: insulation profile around Sox2; the SCR is shaded. c: contacts of the Sox2 promoter relative to the expectation at each separation. d: mean square distance of the tracked pairs above the 14 kb pair (Alexander et al. 2019), and of the Platania pair converted from its median; bars ± 1 standard error over four replicas; dotted lines mark the most the model's sphere allows. Model lengths use the 1 kb clock (needs review). Data: `data/component-sox2_locus.json`.](figures/cal-sox2.svg){#fig:sox2 width=100%}

How to read it:

- **"Not yet a test."** Split into two halves, the model's own map correlates with itself at r = 0.04 and its insulation profile at 0.24. The Sox2–SCR contact of the four replicas is 0, 3.7, 19.5 and 21.2 times expectation. In the bare chain, where the tracked pairs are equivalent, the control pair still comes out 2.0 times farther than the Sox2–SCR pair. A run of 34 s holds about one relaxation time of a 125 kb segment, so these four checks need the longer `standard` runs before they say anything about the model.
- **The contact decay fails for two reasons that this run cannot separate.** The 1 kb chain has too many contacts below 10 kb (the mismatch against the nucleosome-resolution reference described above under "Absolute contacts do not match"). And the chain is alone in a sphere of radius 249 nm, which flattens the curve beyond 50 kb. The bare chain gives the same exponents (−1.53 ± 0.05 and −0.36 ± 0.09), so the failure is not about the extruders.
- **The sphere limits the distances.** Two random points in the sphere are 74,000 nm² apart in mean square. Beads 125 kb apart average 69,000 nm² with cohesin and 73,500 nm² without, so at this separation the wall, not the chain, sets the scale. Averaged over every pair of the window, 111 kb adds 57,900 ± 800 nm²; the three measured pairs add 56,600, 78,600 and 106,000 nm². The model's average agrees with the Sox2–SCR pair, but the control pair is more than this sphere allows. The model can now place the locus inside a 4 Mb chain (`flank_kb`), which raises the limit to 118,000 nm².
- **Cohesin and the CTCF sites act in the measured direction.** They raise the Sox2–SCR contact from 1.4 times expectation in the bare chain to 11.1 (Micro-C: 9.5), with barriers placed from ChIP-seq alone and no enhancer–promoter attraction. Given the scatter between replicas this is a direction, not a number.
- **Dynamics.** Above its 14 kb pair, the model's Sox2–SCR separation has reached 39% of its plateau at 16 s. The measurement at 20 s is 4% above the deletion line and 15% without the subtraction. The model is faster by either reading, but because the 14 kb line shows the same slow curve, the difference cannot be assigned to the clock.

**How transcription responds to contact (Zuin 2022).** In the engine an enhancer multiplies a promoter's on rate while it touches the promoter. Averaged over contacts, the on rate is then linear in contact probability if contacts are fast, or the mean expression is linear in it if they are slow. Fitted to the 139 cell lines with the full SCR, both are clearly worse than a sigmoidal rule:

| Rule | Free numbers | rms error (expression units) | AIC above the best |
| --- | --- | --- | --- |
| Linear on rate (engine, fast contacts) | 3 | 8.15 | 38.3 |
| Linear expression (engine, slow contacts) | 3 | 10.55 | 110 |
| Hill function | 5 | 7.02 | 0.8 |
| Regulatory steps (Zuin et al.; 6 steps here) | 5 | 7.00 | 0 |

![**Expression against contact probability in 139 engineered cell lines** (Zuin et al. 2022), with the regulatory-steps rule and the engine's two linear limits fitted by least squares (the Hill fit is not drawn). b: the same with low contact probabilities stretched. The linear rules overshoot where contact is rare. Data: `data/zuin-response.json`.](figures/cal-zuin-response.svg){#fig:zuin width=80%}

At contact probabilities of 0.04–0.09 (72 lines) the measured mean is 14.6; the linear rules give 17.7 and 18.8, the sigmoidal ones 14.5 and 14.1. This compares response functions in the mean; no simulation was run for it. The data do not separate the Hill function from the regulatory-steps model. The steps model has a mechanism and separates how long a contact lasts from how often it happens, so it was added to the engine as an option (Section 7); the linear rule remains the default, and the engine has not yet been run against these cell lines.

**What comes next.** The `standard` runs (16 runs of about 5 h on CPU, and again inside the 4 Mb chain) decide the map, insulation, Sox2–SCR contact and control-pair checks. No parameter should be fitted to this locus before the short-range contact excess of the 1 kb chain is settled, because any fit would absorb it.
