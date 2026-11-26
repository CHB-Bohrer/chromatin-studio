<!--
Section: Calibration to physical units
Update when: a calibration attempt is run, accepted or rejected, or the calibration tools change.
Code: chromatin_studio/calibration.py, chromatin_studio/kinetics.py, chromatin_studio/components/core.py (PROVISIONAL_CLOCK, NUCLEOSOME_CLOCK),
      references/nucleosome_msd/ (200 bp clock: reference.json, run_clock200.py, fit_clock200.py).
Sources: docs/PROJECT_STATUS.md "Physical calibration is unfinished", references/hansen/.
-->

# Calibration: from reduced units to nanometres and seconds

::: {.box}
**Short version.** Comparing the simulated motion of two points on a 2 Mb chain with live-cell tracking of the Fbn2 locus gives about **47 nm and 0.2 s per reduced unit**. The fit is good on the training data, but the held-out data set fails, the time estimate depends strongly on the assumed localisation noise, and the mapping has not been accepted. It is used only, and always labelled, as provisional. A second, independent clock for one nucleosome per bead (200 bp) gives **12.9 nm and about 13 µs per reduced unit**. The two clocks disagree by about 10× where they overlap, so switching resolutions needs a refitted coarse model.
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

## What is needed to accept it

- A held-out criterion that allows for the measured difference between acquisitions.
- An independent measurement of localisation noise for this data set (this would constrain the clock more than more simulation).
- A decision on the length estimator (single pair or pooled interior pairs).

Even once accepted, one polymer clock gives consistent units; it does not calibrate protein binding, marks or transcription. Each of those needs its own data.

## A second clock at one nucleosome per bead (200 bp)

At 200 bp per bead the reduced mechanics are the same, but the length and time scales are different. They were fitted separately (2026-11-26, status `needs_review`):

1. **Length from geometry, not fitted.** In the engine a bead's excluded-volume diameter equals the rest bond length (0.85 units). Setting that diameter to one nucleosome core (11 nm) gives **12.94 nm per unit**.
2. **Domain size from a measurement.** Live-cell nucleosomes stay within a constraint radius of about 132 nm (Iida et al. 2022, corrected 2025). The calibration chain is 2,000 nucleosomes (400 kb) inside a soft wall of that radius. **[Assumption]** That domain size implies 0.34 mM nucleosomes, which lies inside the 0.13–0.5 mM range from the literature, a consistency check that did not have to pass.
3. **Time fitted to nucleosome motion.** The target is the HeLa single-nucleosome MSD, 0.018 t^0.44 µm² over 0.05–0.5 s (Shinkai et al. 2016). The simulation is passed through a model of the camera before comparison: positions are averaged over the 50 ms exposure (**[Assumption]** exposure equals frame interval) and 15.6 nm localization noise is added.

**Result:** about **13.4 µs per reduced unit** (replica bootstrap 9.5–17.8 µs), with log error 0.049 and MSD slope 0.48 against 0.44 measured. At $\Delta t$ = 0.002 that is about $4\times10^7$ steps per second of biological time, so this resolution suits questions on the scale of seconds. A fully flexible chain cannot match the curve shape, so the bending stiffness was kept. As at 10 kb, the camera model dominates the uncertainty: dropping the blur gives 36 µs and dropping the noise gives 9 µs.

![**The 200 bp clock.** Left: measured single-nucleosome MSD (diamonds) and the simulated MSD after the camera model at the fitted clock, for the stiff chain used (blue) and a fully flexible chain at its own best fit (orange), 4 and 2 replicas. Right: at the same lags, the centre of a 10 kb block of the 200 bp model moves about 10× more than one bead of the Fbn2-fitted 10 kb model. The two clocks are not consistent. Data: `data/clock-200bp.json` (runs of 2026-11-25/26).](figures/cal-200bp.svg){#fig:cal200 width=100%}

**Why the disagreement matters.** A 10 kb bead should move like the centre of the 50 nucleosomes it stands for. It moves about 10× less, which means its friction is about 30× higher than coarse-graining the nucleosome model would give. The 10 kb clock is therefore trustworthy only on the minutes-scale window it was fitted to. To switch between resolutions, the coarse model has to be refitted to match both this short-time reference and the Fbn2 curves. The optional nucleosome attraction (Section 2) is a candidate for the extra slowing at long times. This is the basis of the proposed multiscale design, with coarse beads that carry an explicit list of their nucleosomes (`docs/MULTISCALE_DESIGN.md`).
