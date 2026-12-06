<!--
Section: Calibration to physical units
Update when: a calibration attempt is run, accepted or rejected, or the calibration tools change.
Code: chromatin_studio/calibration.py, chromatin_studio/kinetics.py, chromatin_studio/components/core.py (PROVISIONAL_CLOCK, NUCLEOSOME_CLOCK),
      references/nucleosome_msd/ (200 bp clock: reference.json, run_clock200.py, fit_clock200.py).
Sources: docs/PROJECT_STATUS.md "Physical calibration is unfinished", references/hansen/, docs/JUSUF2026.md (source calibration and this engine's 1 kb clock),
         tools/calibration/jusuf2026-clock/ (branch feat/70k-source-geometry), tools/bead_interior_cost.py.
-->

# Calibration: from reduced units to nanometres and seconds

::: {.box}
**Short version.** Two clocks exist, neither accepted. The 1 kb model fitted to live-cell tracking of the Fbn2 locus gives **47.1 nm and 0.0755 s per reduced unit**, but its 2 Mb box is too small for the 515 kb probe pair, so the fit must be redone in the source's full 70 Mb geometry; that run is set up and needs about one to two days of GPU time. An older 10 kb fit gave 47 nm and 0.2 s. A polymer clock fixes units only; the processes inside each 1 kb bead (binding, release, marks, turnover) need their own calibration, planned below in three tiers.
:::

## The method

The calibration fixes length first, then time:

1. **Length.** Choose two beads separated by the same genomic distance as two labelled sites in the experiment (here 510–520 kb). Match the simulated mean-square separation to the measured one. That gives nanometres per reduced length unit.
2. **Time.** Compute the mean-square displacement (MSD) of that separation over lag time in the simulation and the experiment. Find the single time scale that makes the curves overlap. That gives seconds per reduced time unit.
3. **Hold out.** Test the fixed mapping, without refitting, on a separate set of movies.

The reference data are the public Hansen-lab Fbn2 measurements: 12 conditions and 2,894 trajectories, processed and kept separate. The fitting set has 424 trajectories from 74 movies; 113 trajectories from 18 other movies are held out.

## What the runs found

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

**The first 1 kb fit (2026-11-30, GPU, 4 replicas of 85 million steps).** It gives **47.1 nm per bead** (95%: 46.8–47.8) and **0.0755 s per reduced unit** (95%: 0.072–0.079), with a good fit to the training data (log error 0.058). The length check fails for a clear reason: in one 2 Mb unit at the source's density the sphere is small, and the 515 kb pair already fills it. The local chain does match the source: extrapolating its short-range statistics gives **21.2 nm per bead against their 21 nm**. So the clock above belongs to the small test box, not to the model. The fix is to run the source's own geometry: one 70,000-bead chain (35 copies of the unit) in a sphere of radius 38.2, with no periodic copies. A time-step check showed $\Delta t = 0.008$ is slightly too large (bond length off by 0.05%, 5 standard errors), so two trajectories at $\Delta t = 0.004$ are needed, about 20–43 hours on the project's GPU. The scripts are ready (`tools/calibration/jusuf2026-clock/`); the run is the next step (Section 13).

Their settings imply a mean cohesin residence of about 4.5 min away from CTCF, against roughly 22 min measured for cohesin overall (Hansen et al. 2017). Residence differs between cohesin populations and conditions, so this is an open point to revisit when the fit is in, not a verdict on either value. Separately, a clock scan of the 200 bp model against single-nucleosome motion is under review; at kb scales the two resolutions differ by about a factor of two in spatial size, which the 1 kb fit will test directly.

## What is needed to accept the polymer clock

- The 70,000-bead fit above, with its built-in checks: length near 21 nm, and with the fitted clock the cohesin speed of 550 bp/s should reproduce the source's looping in seconds.
- A held-out criterion that allows for the measured difference between acquisitions.
- An independent measurement of localisation noise for this data set (this would constrain the clock more than more simulation).

## A second clock at one nucleosome per bead (200 bp)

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
