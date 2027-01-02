# Research-grade simulations: the standard

Every simulation result in this project carries one of three sampling labels. The label says how far the number can be trusted as a statement about the model. It says nothing about whether the model is right.

| Label | Meaning |
| --- | --- |
| **Research grade** | Every criterion below is met, or does not apply for a stated reason. |
| **Preliminary** | At least one criterion is not met or was not assessed. The number may be reported, with this word next to it, and may not be used as a conclusion, a calibration target or the input of a fit. |
| **Pipeline test** (`smoke`) | Shows that the code runs. Its numbers are not evidence. |

The label is separate from the evidence level (numerical, analytical, experimental; [COMPONENT_STUDIES.md](COMPONENT_STUDIES.md)) and from pass or fail. A preliminary run can pass and a research-grade run can fail. Standard version 1 was adopted 2026-12-25 at the owner's request ("make these simulations research grade"). Version 1.1 (2026-12-30, the owner's choice) adds one thing: a smallest relevant difference of 1% for the time-step and size checks (criteria 5 and 6; "A clear but small difference" below). Version 1.2 (2027-01-01, the owner's choice) corrects how "2 standard errors" is read when the errors come from few replicas: the limit is then the quantile of Student's t at the same level ("Comparisons between few replicas" below). Shared code: `chromatin_studio/sampling.py`.

## Why a run can finish fast and still be wrong

A simulation only knows about the states it has visited. A polymer keeps a memory of how it was started, and that memory fades on the **relaxation time** of the length scale in question, which grows with the square of the genomic separation. A run shorter than that time returns its starting state with noise on top, however many frames it writes. Frames taken close together are also not independent samples, so an error bar computed over frames is too small.

The live-cell clock fit took days because it followed 70,000 beads for 351,000 time units. Most runs of 2026-12-25 followed 240 to 2,000 beads for 240 to 10,000 time units. Measured on the 1 kb chain itself (below), the longest of those settles a 2 Mb model up to about 8 kb, and the shortest up to about 2 kb.

## The criteria

All apply to a result, not to a study: one study can hold a research-grade number and a preliminary one.

| # | Criterion | Threshold | Why this value |
| --- | --- | --- | --- |
| 1 | **Relaxation time measured.** τ is the longest relaxation time of what the conclusion rests on. For a polymer result it is the time at which the autocorrelation of the separation vector of two loci at the largest separation used falls to 1/e. For a kinetic result it is the slowest configured or measured turnover (residence time, cohesin lifetime, mark lifetime). | Measured in a run at least 10 τ long, or fixed exactly by the model's constant rates. A scaling estimate does not count. | A relaxation time read off a run that is not at least an order of magnitude longer is itself unreliable (Chodera 2016; Grossfield et al. 2018). |
| 2 | **Burn-in and independence of the start.** | Discard at least 5 τ. Two different families of starting states (for example compact and extended) agree within 2 combined standard errors. The second half of the production agrees with the first. | A single slow mode has decayed to under 1% after 5 τ, but a chain segment inside a longer chain relaxes with a power-law tail, so no fixed multiple is safe alone: equilibrium results must not depend on the start (Grossfield et al. 2018), and distances must be checked on every length scale, not only the largest (Auhl et al. 2003). Janke (2008) suggests waiting about 20 exponential autocorrelation times when τ is not well known. |
| 3 | **Production length.** | At least 10 τ per replica (per arm after the fork, in paired designs). | Each replica must see its slowest motion turn over several times (Chodera 2016; Grossfield et al. 2018). |
| 4 | **Independent replicas and honest error bars.** | At least 8 replicas, each with its own seed and its own starting state; at least 16 when another calibration is fitted to the number. Errors are standard errors over replicas (or over blocks at least 2 τ long), never over frames, with n stated and a 95% interval from Student's t. Well separated chains or segments of one large system count as replicas if there are at least 2 separate runs. | 5 to 10 replicas is the published minimum (Knapp et al. 2018); below 10 all points should be shown (Grossfield et al. 2018); repeats that share a start are not independent (Gapsys and de Groot 2020). The standard error from n replicas is itself known only to 1/√(2(n−1)): 71% for 2, 27% for 8, 18% for 16. Blocking: Flyvbjerg and Petersen (1989). |
| 5 | **Time step.** | Halving Δt, and halving the reaction interval K (or K = 1), changes each headline observable by less than 2 combined standard errors, or by an amount that is clear but small: the difference plus 2 standard errors is at most 1% of the value (version 1.1). | The scheme is operator split and its averages carry a time-step error (Leimkuhler and Matthews 2013); it is a numerical parameter, not a model parameter. |
| 6 | **System size.** | Doubling the chain or its environment changes each headline observable by less than 2 combined standard errors or by a clear but small amount (as in criterion 5), or the claim uses only separations below the measured onset of the wall effect (`environment_size`). | A chain alone in its sphere is distorted beyond a separation set by the sphere (Section 10 of the paper). Apparent size effects must be told from noise with replicas (Gapsys and de Groot 2020). |
| 7 | **The check could have failed.** | The standard error of the run is at most half the deviation the check allows. A pass obtained through the "3 × SEM" allowance is **inconclusive**, not a pass. Tolerances are fixed before the run and never changed to pass. | Otherwise noise decides the outcome. |
| 8 | **Provenance.** | Run from a frozen copy of merged code; seeds, engine, backend, precision and Δt recorded; raw output kept; no "code changed since the run" flag on files that affect the simulation. | So that a number can be reproduced and attributed. |

**Three kinds of result.**

- *Steady state*: an average over a stationary run. All criteria apply.
- *Relaxation*: a transient followed from a prepared start, such as territories mixing. Burn-in, drift and the two-start check do not apply. The run must cover at least 1 τ of the mode it follows, with 8 independent replicas, and nothing is claimed beyond the run length.
- *Paired perturbation*: baseline, control and perturbed arms forked from one equilibrated state. Burn-in applies to the shared start and production to each arm; errors are over replicas of the paired difference; the control arm must pass no more entries than the false-discovery rate allows.

**Where a criterion does not apply.** Each case needs its reason written into the report.

- A check against an exact closed-form answer that passes with adequate precision (criterion 7) needs no separate time-step or size run: the exact answer is the limit they would approach.
- Constant-rate kinetics with a known spectrum (two-state turnover, the telegraph promoter, extrusion on a lattice) need no second starting state and no drift test once the burn-in exceeds 5 τ.
- A 1D lattice has no confining wall.
- A fitted estimate reported with its own interval has no acceptance window (criterion 7).

**A clear but small difference (version 1.1, 2026-12-30).** A finite time step always changes an average a little, and so does a finite system. A test of "no difference within 2 standard errors" therefore fails as soon as a run is precise enough, and a noisier run of the same model would pass. The case that raised it: the 1 kb chain of the contact calibration, where the mean square bond length is 0.052% ± 0.006% smaller at half the time step (8 standard errors) while the other 14 observables agree within 1.8. The owner was given three options on 2026-12-30 (count differences under 1% as met; keep the rule; tie the margin to each check's own window) and chose the first. The rule:

- Criteria 5 and 6 only. An observable is met when its difference is within 2 combined standard errors (with several observables, the 5% level shared among them, as before), **or** when the relative difference plus 2 relative standard errors is at most 1% of the value. The bound counts, not the difference: 0.9% ± 0.1% is not met.
- A difference accepted the second way is a known error of the number. It is stored in the grade (`small_differences`) and printed with the number wherever the number is reported.
- The two-start and drift tests keep the plain rule. At equilibrium their true difference is zero, so a clear difference there is a finding, however small.
- An observable without a usable relative scale (a difference or a quantity that can be zero) has only the first route.
- Why 1%, argued without the case that raised it: the audit of 2026-12-25 had already counted the two clocks' time-step checks as met at 0.5% and 0.8%; the bead length itself differs by 7 to 8% between the clones of the 150 kb data; distance checks in the studies use 10% windows; and the update rule's own error on the stiffest term, the bond, at Δt = 0.004 is of the order of 0.1% (an estimate), so 1% does not wave through a time step that is set wrongly. A check that fixed its own allowed deviation before the run (for example the displacement benchmark's 5%) keeps it.
- What it changed: none of the 30 audited labels (none failed criterion 5 or 6 on a measured difference). It does not make any run shorter.

**Comparisons between few replicas (version 1.2, 2027-01-01).** Every "within 2 standard errors" in this standard is a test at a two-sided level of 4.55%, shared among the headline observables when there are several (Bonferroni). Version 1 took the limit from the normal distribution: 2.00 for one observable, 2.96 for 15. That is right when the standard error is known. Here it is estimated from the scatter of a few replicas, so it is itself uncertain, the statistic follows Student's t, and large values occur by chance far more often than the normal limit allows. The case that raised it: the doubled chain of the contact calibration, 4 chains from each of two kinds of start, whose families differed by 0.19% in the contact probability at 2 kb, 3.57 standard errors, in one of 15 observables. The rule is argued here without that case, from the replica counts alone. In 200,000 simulated runs per design with nothing wrong (normal scatter, 15 independent observables; correlated observables give the lower figures):

| Comparison | A sound run fails, normal limit | A sound run fails, Student's t |
| --- | --- | --- |
| 4 replicas against 4 | 24% to 32% | 2.5% |
| 8 against 8 | 11% to 14% | 3% to 4% |
| 4 against 8 | 20% to 27% | 5% |
| 16 against 8 | 10% to 13% | 4% to 5% |
| drift over 8 replicas | 27% | 4% |
| drift over 16 replicas | 14% | 4% |

The owner was given three options on 2026-12-30 (use the small-sample limit; keep the limit and ask for 8 replicas of each kind of start; keep everything) and chose the first on 2027-01-01. The rule:

- The level does not change: 4.55% two-sided, shared among the headline observables. The limit is the quantile of Student's t at that level for the comparison's degrees of freedom: replicas − 1 for the drift over replicas, and the Welch–Satterthwaite value for two groups of replicas (between the smaller group's replicas − 1 and the sum of both). Examples for one observable: 2.52 at 6 degrees of freedom, 2.43 at 7, 2.20 at 14, 2.09 at 30. For 15 observables: 4.79 at 6, 3.58 at 14, 3.23 at 30. With many replicas it tends to the normal limit.
- It applies to every comparison of this standard that is stated in standard errors: the two kinds of start, the drift, the time step and the system size, in main cases and in companion cases. The 1% rule of version 1.1 and split R-hat are unchanged.
- A grade that is given no degrees of freedom keeps the normal limit. That is the stricter of the two, so leaving them out can only lower a label, never raise one.
- **The wider limit costs sensitivity, and the report must say how much.** The difference that is detected 80% of the time, on one of 15 observables, is 7.0 standard errors of the difference with 4 replicas against 4 (3.9 under the old limit), 5.1 with 6 against 6 and 4.6 with 8 against 8. Criterion 7 still applies to every such comparison: its standard error must be at most half the deviation that matters, stated before the run. A comparison between two small, noisy groups that cannot fail proves nothing, whatever limit it is held to.
- It is not a reason for fewer replicas. Criterion 4 (8 replicas, 16 for a reference) is unchanged.
- What it changed: none of the 30 audited labels. No audited result failed on a comparison that the wider limit would pass.

**Companion cases (clarified 2026-12-28; no threshold changed).** The case at half the time step, the case at double size, and any case that exists only to supply one criterion of another result (for example a bare chain compared with a larger reference chain) are checks, not results. Version 1 asks of them a difference in standard errors, and `sampling.grade` takes only that value; it did not say how the companion itself must be sampled. It must be sampled like this:

- Never shorter than the main case, with its own seeds and with errors over replicas.
- When the comparison is of a stationary mean, the companion shows directly that this mean is equilibrated in itself, on the compared observable: two families of starting states that begin clearly apart and end within 2 combined standard errors, second half against first half within 2, split R-hat at most 1.1 (the thresholds of criterion 2).
- Each of those comparisons could have failed (criterion 7): its standard error is at most half the deviation the check allows. A start test between two noisy families proves nothing.
- The companion's burn-in and production are reported in units of its own relaxation time, or of the lower bound on it. When that time is longer than the main case's, burn-in 5 and production 10 of the companion's own time are not required for the criterion to count, because a stationary mean needs an equilibrated average and an honest error, not a resolved correlation time, and both are tested directly above.
- A number taken from a companion case and stated by itself is a result like any other and carries its own label.
- A reference that a companion is compared with must itself be research grade at that separation, or the criterion is not met.

**What the standard does not cover.** It does not say that a parameter is right, that a clock is accepted or that a comparison with an experiment is fair. Those remain the evidence labels and the scientific distinctions in `AGENTS.md`.

## How slowly the 1 kb chain relaxes (measured)

Measured on 2026-12-25 on the bare 1 kb chain (Jusuf et al. 2026 mechanics, no cohesin, no attraction): 2,000 beads in their density-0.3 sphere, Δt = 0.004, compiled engine on a cloud CPU, 4 runs of 80,000 time units with the first 20,000 discarded, 32 locus pairs per separation. τ is the time at which the autocorrelation of the separation vector falls to 1/e (`sampling.vector_relaxation`). Summary data: [`paper/data/relaxation-1kb.json`](paper/data/relaxation-1kb.json); figure in Section 10 of the paper.

| Separation | τ (time units) | Textbook (Rouse) estimate | Sampled time / τ | Status |
| --- | --- | --- | --- | --- |
| 5 kb | 227 | 11 | 266 | resolved |
| 10 kb | 853 | 42 | 70 | resolved |
| 14 kb | 1,573 | 83 | 38 | resolved |
| 20 kb | 3,118 | 169 | 19 | resolved |
| 35 kb | about 8,900 | 517 | 7 | not resolved |
| 50 kb | about 16,000 | 1,055 | 4 | not resolved |
| 80 kb | about 24,000 | 2,700 | 2.5 | not resolved |
| 125 kb | about 33,000 | 6,590 | 2 | not resolved: three of the four runs did not reach 1/e within 60,000 time units |

With the provisional clock (3.40 ms per unit, preliminary and needs review) these are 0.8 s at 5 kb, 11 s at 20 kb and about 110 s at 125 kb.

What follows from it:

1. **The textbook estimate is about 20 times too short.** For 5 to 20 kb, τ = 10.8 × s^1.89 time units (s in kb), against s²/2.37 for an isolated segment. A segment inside a longer chain does not relax with one exponential: its vector still holds 0.80 of its correlation after one Rouse time, 0.47 after 10 and 0.23 after 50. The studies of 2026-12-25 sized their runs with the Rouse estimate.
2. **The tail is long.** After 5 τ the vector still holds 0.16 to 0.19 of its correlation, and 0.1 only after about 19 τ. Squared quantities such as the mean-square distance lose memory faster (integrated time 500 time units at 20 kb), which is why 5 τ of burn-in is workable, but it is also why criterion 2 demands two kinds of starting state and does not rely on the multiple alone. At 125 kb the mean-square distance still differed between the four runs after 60,000 time units (split R-hat 1.19).
3. **Beyond about 50 kb the chain's own sphere caps the time.** In 2,000 beads the times bend below the law and level near 25,000 to 35,000 time units, because two loci 125 kb apart are already as far apart as the sphere allows. A 400-bead chain caps at 4,900 (measured by the thread on the 1 kb contact mismatch, 8 replicas of 64,000 time units). A larger system follows the law further: 99,000 at 125 kb and 1.4 million at 515 kb if it held that far, which is an extrapolation, not a measurement.
4. **What a research-grade run costs.** 15 τ per replica (5 discarded, 10 sampled) is 12,800 time units for a result at 10 kb, 47,000 at 20 kb, 240,000 at 50 kb and about 500,000 at 125 kb in a 2 Mb model. On one CPU core with the compiled engine (0.19 ms per step for 2,000 beads) that is 10 minutes, 37 minutes, 3.2 hours and 6.6 hours per replica, times 8 replicas, plus the half-time-step and double-size cases. The longest sampled time on 2026-12-25 was 7,500 time units.

This measurement used 4 runs from one kind of starting state. It is good for sizing runs. Each study still measures τ in its own run, because cohesin, attraction, the chain length and the sphere all change it.

## How to apply it

**In a study or script.** Store the production series of each headline observable per replica, and the separation vectors of about 16 to 32 locus pairs at the largest separation used. Then:

```python
from chromatin_studio import sampling

relaxation = sampling.vector_relaxation(vectors, sample_interval)   # (replicas, samples, pairs, 3)
series = sampling.series_diagnostics(values, sample_interval)       # (replicas, samples)
half_dt = [{"observable": name, **sampling.compare(mean_half_dt[name], sem_half_dt[name], mean[name], sem[name],
                                                   n_half_dt, n)}   # replica counts give the degrees of freedom
           for name in headline]                                    # the same for the doubled size and the two starts
block = sampling.grade(kind="steady_state", scale=scale, tau=relaxation["tau"], tau_source="measured",
                       tau_resolved=relaxation["resolved"], burn_in=..., production=..., replicas=...,
                       independent_starts=True, drift_z=series["drift_z"],
                       drift_freedom=series["drift_degrees_of_freedom"], start_checks=..., tests=len(headline),
                       timestep_checks=half_dt, size_checks=..., precision_ratio=..., provenance_clean=...)
```

With several headline observables pass one record per observable (`drift_checks`, `start_checks`, `timestep_checks`, `size_checks`): each is then held to its own limit, since the degrees of freedom of two small groups differ from one observable to the next. A single worst z (`drift_z`, `start_z`, `timestep_z`, `size_z`) takes its degrees of freedom from `drift_freedom`, `start_freedom`, `timestep_freedom`, `size_freedom`; without them the normal limit applies. `sampling.z_limit(tests, degrees_of_freedom)` returns the limit. Do not compute it anywhere else.

Put `block` into the report as `summary["sampling"]`. Whatever is not passed counts as not assessed, and the label is then preliminary. `timestep_z` and `size_z` (the worst z alone) still work and have only the 2 standard error route; pass the records to use the 1% route, and print `block["small_differences"]` next to the numbers they belong to. `sampling.check_power(check)` says whether one check record could have failed. `sampling.equilibrated_separation(...)` gives the largest separation a run is equilibrated to; a polymer result states it.

**Scales.** `smoke` stays a pipeline test. A scale that is meant to produce results is sized from the measured τ: burn-in 5 τ, production 10 τ, 8 replicas with two families of starts, plus one case at half the time step and one at double size. Shorter scales (`pilot`, and any `standard` that falls short) stay useful for finding errors and are labelled preliminary.

**In the paper and the status pages.** A preliminary result carries **[Preliminary]** where it is stated, with what is missing. The table in Section 10 of the paper lists every result with its label. It is generated, not typed: the facts of each run are in [`paper/data/research-grade-audit.json`](paper/data/research-grade-audit.json), and `python docs/paper/analysis/research_grade.py` computes the labels with `sampling.grade` and writes the tables. After a rerun, change the facts there, never the label.

## Where the existing results stand (2026-12-25)

The full table is [`paper/data/research-grade-table.md`](paper/data/research-grade-table.md) (Section 10 of the paper). In short:

**9 of the 30 results are research grade** (7 on 2026-12-25; the CTCF deletion scan of the influence readout was rerun at research scale on 2026-12-29: 16 replicates, burn-in 5.3 and production 171 cohesin lifetimes, 16 more at half the reaction interval; the environment-size test was rerun at research scale on the owner's PC and finished on 2027-01-02: 8 replicas per size from two kinds of start, burn-in 7 and production 14 measured relaxation times in its limiting case, one size at half the time step. Its label is about sampling: 2 of its 8 checks fail because their analytical reference does not hold for a single chain, and its onsets are measured against a three-frame reference that is itself preliminary; paper Section 10). The other seven are the closed-form checks of displacement over time (free particles and a Rouse chain), protein diffusion, two-state protein binding, nucleosome turnover, mark decay, cohesin extrusion on its lattice and the telegraph promoter. Each is either constant-rate kinetics with an exactly known relaxation time, run for many of those times with 8 or more replicas, or an ensemble drawn from the exact equilibrium.

**21 are preliminary**, for four different reasons:

- **Passed on noise (3).** The ideal chain, the worm-like chain and the envelope tethers pass their checks only because their own error bar is as large as the allowed deviation. The worm-like chain run gives a persistence length of 47.9 ± 3.6 nm and cannot tell 45.6 from 50 nm.
- **Too few replicas and nothing else checked (6).** The three comparisons with experiments (Donovan 3 replicas, Kilic 3, Sox2 search 2), the 1 kb against 200 bp comparison (3), the protein pool (2 to 4) and the droplets (1). None measured a relaxation time or repeated a case at half the time step.
- **The 1 kb studies of 2026-12-25 (5).** All are shorter than the chain's own relaxation time: the Sox2 locus pilot, the 3D influence test, both strand-crossing results, and the engine comparison for slow observables.
- **Long and careful, but never measured against its relaxation time (7).** The three polymer clocks, the bead-interior tables and spreading factor, the contact rule and the isolated-segment free energies. These took days and include their own stationarity or time-step checks; what is missing is the measured relaxation time that says whether days were enough.

None of the 21 is known to be wrong. The label means the run cannot yet show that it is right.

## Reruns needed and what they cost

Generated table: [`paper/data/research-grade-reruns.md`](paper/data/research-grade-reruns.md).

Twelve reruns would settle the 21 preliminary results (the influence rerun is half done: its CTCF scan is finished, its domain test is on hold; the environment-size rerun finished on 2027-01-02 and left the list). Sizes follow from the measured relaxation times and costs from measured step times (compiled engine, one cloud core: 98 ns per bead per step for a bare chain; the 2 Mb Sox2 locus with cohesin 0.23 to 0.28 ms per step with reactions every 16 to 64 steps and 0.58 ms with reactions every step; the same locus among 13,000 filler particles 2.35 ms). They are estimates, good to about a factor of two, and each run measures its own relaxation time before its length is final.

- **Cheap, cloud, about 450 core-hours in all** (5 days on one 4-core session, less when spread over the threads that own the studies): the three closed-form checks, strand crossing, the 3D influence test, the engine comparison and the comparisons with experiments (environment size was on this list and is done). The three cross-region studies have since been sized from measured relaxation times and timed for the home PC's processor, where they run instead: environment size about 240 (finished 2027-01-02), strand crossing about 110 (running) and the influence study about 1,065 core-hours (its domain test with bridging readers, 2026-12-26), in place of their share of this figure.
- **Sox2 locus, the expensive one:** 1,300 to 3,900 core-hours on the home PC's processor for 8 replicas with and 8 without cohesin inside surroundings, because one replica needs 500,000 to 1.5 million time units. The time-step and reaction-interval checks on the 2 Mb locus alone add about 440 core-hours.
- **Clocks:** the check of the saved frames of the two 70,000-bead runs is done (`tools/calibration/jusuf2026-clock/sampling_70k.py`, 2026-12-25, on the owner's PC). The 515 kb pair had not relaxed: its vector keeps 0.79 of its correlation at the longest lag (about 1.2 million time units to 1/e by extrapolation, against 250,000 sampled), and its mean-square distance fell 5% from the first to the last quarter. The existing fit was then run on each quarter of the frames (`analyze_70k.py --frames`, fit half of the data, window 20 to 80 s): length 20.89, 21.12, 21.34, 21.48 nm and time 4.11, 4.32, 4.54, 4.70 ms per unit, so +2.8% and +14% from first to last quarter, not levelled off. The fit window moves the time another 10% (4.41 ms at 20 to 80 s against 4.01 at 20 to 200 s). These are fit-half values; the working 3.40 ms is the fit to all acquisitions and is biased low by the same drift. The range is 1.9 to 4.0 ms between the two acquisition sets and up to 4.7 ms with drift and window counted. 21.3 nm and 3.40 ms stay as preliminary working values. No trajectory of that length can settle the 515 kb scale (10 relaxation times is about 12 million time units, 18 days of the RTX 3090 per trajectory), so no GPU rerun is recommended. The owner chose on 2026-12-25 to add a second fit to a pair 150 kb apart (Mach et al. 2022; `references/mach2022/`). First look, preliminary and not a fit: the measured distances imply 22.7 to 23.9 nm per bead. The preliminary fit from the saved 70,000-bead frames ran on 2026-12-25: length 23.9 nm (no CTCF sites) and 22.7 nm (CTCF sites), 7% to 13% above the 515 kb length on the same frames, stable between halves of the frames; the 150-bead vector keeps 0.44 of its correlation at the longest lag, so its relaxation time is above 125,000 and unresolved. It gave no usable time: the measured curve is nearly flat (time goes as the fifth power of amplitude), 45% of its first point is localization error, and the measured distance spreads 44% to 68% more than the model's can (twice its variance 0.077 and 0.083 µm² against 0.054 and 0.049 on the frames), so the one fitted value, 1.59 ms, is a symptom of that and not a clock (paper Section 11). A longer run would firm up the lengths; it would not settle the time. The deposited tracks then showed (2026-12-26) that the measured vector is 2.0 to 2.7 times wider along the optical axis than in the image plane; from the two in-plane axes the length is 19.8 to 22.9 nm by clone, on both sides of the 21.2 nm of the 515 kb pair, and the extra spread is mostly that anisotropy. The time from the shape of the in-plane vector, with the in-plane error fitted as well, is 4.6 to 6.2 ms per unit in all three clones (preliminary; error 71 to 81 nm per axis; with a small assumed error 2.0 to 3.9 ms and a poor fit). The 515 kb pair gives 4.1 to 4.7 ms on the same frames, so both data sets point above the working 3.40 ms; the working value is unchanged until the owner decides. The owner chose on 2026-12-26 to make the long run first (`tools/calibration/jusuf2026-clock/long_70k.py`; stage 1: both saved runs to 1,000,000 production units, started 2026-12-27). Halfway reading reported from the PC (2026-12-29, 500,000 units, preliminary): relaxation time at 150 kb about 193,000 time units, not resolved, split R-hat 1.435; 15 relaxation times are then about 2.9 million units per trajectory; R-hat (1.742 at 250,000 units) falls as one over the analysed length and reaches 1.1 only at about 2.5 million analysed units, so the planned length is about 3.5 million per trajectory with the first 5 relaxation times discarded; the second kind of start is a trajectory from a compact start (`run_70k.py --start compact`). The free-error fits did not move when the run doubled (4.9, 5.7, 5.3 ms per unit at 30 to 300 s) and rise with the window to 6.1 to 7.3 ms at 900 s (preliminary). Reading at 1,000,000 units (2026-12-30, preliminary): relaxation time 188,680 units, still not resolved; split R-hat 1.254; and the chain is not stationary: the mean-square distance at 150 beads is 3.1% lower in the second half than in the first (z −3.15) and the fitted times rose 2.9% with it (5.1, 5.9, 5.5 ms). The target was then 3.8 million units per trajectory, with readings when the compact run reaches 1,000,000 and when both reach 2,000,000 (`sampling_70k.py --windows`). **Wall (2027-01-01, preliminary):** both clock fits average over all pairs in the sphere, and pairs near its wall are shorter (all pairs 0.886 ± 0.009 of the inner fifth of the volume at 150 beads). Measured with interior pairs only (`--inner-fraction 0.2`): fitted time 13% smaller, length 6% shorter, relaxation time 245,632 units (unresolved), split R-hat 1.142, and the same slow fall of the distance. The target is now 4.2 million units, which covers 5 plus 10 relaxation times of the interior pairs up to 280,000 units. Open question to the owner (2027-01-01, not a change made here): criterion 6 accepts a claim below the wall onset, which is a 10% shortfall against the chain's own all-pair curve (448 kb for this chain), while against the interior the all-pair value is already 8% short at 100 kb and 11% at 150 kb; whether results that rest on distances or contacts must count only pairs away from the wall is theirs to decide. Research grade then needs the saved runs continued to 5 plus 10 relaxation times at 150 kb and one run from a different start, about 8 days of the RTX 3090, or about 4,000 core-hours on a processor (a 4,000-bead chain cannot stand in: its sphere acts beyond about 58 kb); that run needs the owner's go-ahead.
- **Waiting on other work:** the contact rule and its 200 bp reference have their own staged plan on the home PC's processor (90 to 230, then 200 to 600, then 800 to 2,200 core-hours), and the 1 kb against 200 bp comparison waits for that reference; the bead-interior tables and the protein pool need small additions on the home PC.

No long run was started by this audit. Long runs need the owner's go-ahead (`AGENTS.md`).

## Sources

- Auhl R, Everaers R, Grest GS, Kremer K, Plimpton SJ. Equilibration of long chain polymer melts in computer simulations. J Chem Phys 119:12718 (2003). arXiv:cond-mat/0306026.
- Chodera JD. A simple method for automated equilibration detection in molecular simulations. J Chem Theory Comput 12:1799 (2016). doi:10.1021/acs.jctc.5b00784.
- Flyvbjerg H, Petersen HG. Error estimates on averages of correlated data. J Chem Phys 91:461 (1989). doi:10.1063/1.457480.
- Gapsys V, de Groot BL. On the importance of statistics in molecular simulations for thermodynamics, kinetics and simulation box size. eLife 9:e57589 (2020). doi:10.7554/eLife.57589.
- Gelman A, Rubin DB. Inference from iterative simulation using multiple sequences. Stat Sci 7:457 (1992); split form and stricter thresholds for long chains in Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner PC, Bayesian Anal 16:667 (2021).
- Grossfield A, Patrone PN, Roe DR, Schultz AJ, Siderius DW, Zuckerman DM. Best practices for quantification of uncertainty and sampling quality in molecular simulations. Living J Comput Mol Sci 1:5067 (2018). doi:10.33011/livecoms.1.1.5067.
- Janke W. Monte Carlo methods in classical statistical physics. Lect Notes Phys 739:79 (2008). doi:10.1007/978-3-540-74686-7_4.
- Knapp B, Ospina-Forero L, Deane CM. Avoiding false positive conclusions in molecular simulation: the importance of replicas. J Chem Theory Comput 14:6127 (2018). doi:10.1021/acs.jctc.8b00391.
- Leimkuhler B, Matthews C. Rational construction of stochastic numerical methods for molecular sampling. Appl Math Res Express 2013:34 (2013). arXiv:1203.5428.

The thresholds are this project's choices within what these sources recommend; none of the sources prescribes these exact numbers. Split R-hat is reported as a diagnostic with the classical limit of 1.1: replicas that hold about 10 relaxation times give values near 1.05 even when converged, so the 1.01 of Vehtari et al. would demand runs ten times longer than criterion 3.
