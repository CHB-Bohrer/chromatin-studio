# The Sox2 locus in mouse ES cells: an end-to-end test of the 1 kb model

The owner chose mouse ES cells and Sox2 as the first system to calibrate end to end (2026-12-06); a human cell line follows once the pipeline works. This page describes the pipeline built on 2026-12-25: the public data, what each source turned out to be, the locus model, the comparison study and its first result.

**Nothing in the model is fitted to this locus.** Polymer and extrusion are the Jusuf et al. 2026 baseline ([JUSUF2026.md](JUSUF2026.md)); CTCF sites come from ChIP-seq; lengths and times come from the 1 kb clock fitted on a different locus (Fbn2; `core.KB1_CLOCK`, 21.3 nm and 3.40 ms per unit, **preliminary and needs review**). Every experimental check here is therefore a **prediction**, and a failed check is information about the baseline, not a fitting error.

## The data

| Source | What it gives | In the repository | Used as |
| --- | --- | --- | --- |
| Hsieh et al. 2020, Micro-C, mouse ES cells (4DN `4DNFINNZDDXV`) | Contact map at 1 kb | `references/sox2/microc_window_1kb.npz`, `microc_ps_1kb.csv` | Contact decay, map, insulation, Sox2–SCR contact (shape and ratios only) |
| ENCODE CTCF ChIP-seq (`ENCSR362VNF`, second opinion `ENCSR000CCB`) + JASPAR `MA0139.1` + GRCm38 sequence | Where CTCF binds, how strongly, which way each motif points | `references/sox2/locus.json` | **Model input** (barriers) |
| Alexander et al. 2019 (eLife), per-frame 3D tracks of label pairs, 20 s frames | Distance distributions and motion of Sox2–SCR, two control pairs and a deletion line | `references/sox2/alexander2019_tracking.json` | Distances in nm, relaxation in s |
| Platania et al. 2024 (Sci. Adv.) | Median 2D Sox2–SCR distance, 164 nm | `references/sox2/measurements.json` | Distance in nm |
| Chen et al. 2014 (Cell) | Sox2 residence and search times | `references/sox2/measurements.json` | Already used by the `tf_binding` study |
| Zuin et al. 2022 (Nature), 216 cell lines | Expression against enhancer–promoter contact probability | `references/zuin2022/` | Contact-to-activity rule (below) |

Rebuild: `python tools/calibration/sox2-locus/build_reference.py --cache <folder outside the repository>` and `python tools/calibration/zuin2022/build_reference.py --cache <same>`. Provenance, licences and checks: [`references/sox2/README.md`](../references/sox2/README.md), [`references/zuin2022/README.md`](../references/zuin2022/README.md).

### What the sources turned out to be

1. **Zuin 2022 is not a Sox2-locus measurement.** It is a Sox2 promoter reporter with a mobile Sox2 control region (SCR) in a neutral domain on chromosome 15. It does not constrain the Sox2 window. It does constrain how transcription responds to contact probability, and it is used for that.
2. **Alexander's distances carry a large offset.** Their labels are 253 nm apart on average when only 14 kb of DNA separates them (their line with 1–112 kb deleted) and 339 nm at 125 kb. The stated localization precision (10–50 nm per axis) does not account for 253 nm; label arrays of several kb, and what the offset is made of, are not resolved here. The comparison therefore uses **mean square distance above the deletion line**: 56,600 ± 12,100 nm² added by 111 kb. This subtraction is this repository's choice, not the paper's; the paper uses the deletion line as the picture of a permanent Sox2–SCR contact.
3. **With that, the two imaging studies agree.** Platania's median 2D distance of 164 nm corresponds, for a Gaussian coil, to 58,200 nm² in 3D for 114 kb. The raw numbers (339 nm mean 3D against 164 nm median 2D) do not agree.
4. **The control pair is more extended.** Labels 43 and 164 kb beyond the Sox2 start, which straddle the boundary at the SCR, gain 106,000 ± 17,500 nm² over the deletion line, 1.9 times the Sox2–SCR pair at almost the same genomic separation. The SCR–control pair gains 78,600 ± 15,300 nm².
5. **Every line relaxes on the same slow curve, the 14 kb line included.** The two-point mean squared displacement of the separation vector is 15–22% of its plateau at 20 s and 60–65% at 1,000 s in all five ES lines. A 14 kb pair has no chain relaxation that slow in this model, so the slow part belongs to whatever makes the offset (or to motion of the nucleus), not to the chromatin between the labels. Above the deletion line the Sox2–SCR pair reaches 4% of its plateau at 20 s, 17% at 100 s and 56% at 1,000 s; without the subtraction 15%, 28% and 60%. The true relative motion lies between the two. **This data set constrains distances well and dynamics poorly.**
6. **Coordinates.** Sox2's coding start occurs once in the downloaded sequence, inside the annotated gene. All seven sgRNA targets of Alexander 2019 were found in the mm10 sequence, each 101,078 bp from its printed mm9 position. The Micro-C window has no duplicate pixels.
7. Not obtained: Region Capture Micro-C of the Sox2 region (Goel 2023; mm39, files not reachable), H3K27ac or accessibility tracks (enhancer elements are placed from the literature), Platania's deposited tables (CC BY-NC; only the published numbers are used).

## The model

`chromatin_studio/loci.py`, `sox2_locus_config(...)`; preset `sox2_locus_1kb` in the application.

| Part | Value | Status |
| --- | --- | --- |
| Window | mm10 chr3:33,650,000–35,650,000; 2,000 beads of 1 kb; Sox2 start at bead 1000; SCR at beads 1105–1112 | From the annotation |
| Chain | Jusuf 2026 bond, bending, soft core; sphere at volume density 0.3 | Baseline, not fitted here |
| Extruders | One per 240 kb, 150 kb per leg; legs at 550 bp/s when a clock is given | Baseline |
| CTCF barriers | 22 of 32 peaks have a motif of at least 10 bits; plus strand stalls legs moving left, minus strand legs moving right | Positions and directions from data |
| Capture probability | 0.95 × s / (s + 1), s = peak signal over the genome-wide median | **[Assumption]**, two adjustable numbers |
| E–P attraction (optional) | 3 kT well between the promoter bead and SRR107, SRR111 | Baseline's stand-in; off by default |
| Flanks (optional, `flank_kb`) | Plain chain on both sides, same sphere density; extruders load there, no CTCF sites or elements. 1,000 kb per side reaches the engine's limit of 4,000 beads | Off by default; stands in for neighbouring chromatin, not for its real features |
| Regulation layer (optional, on in the preset) | The working model's Sox2-like factor, p300, nucleosome sites and one gene, placed on the promoter and the two SCR elements | Rates illustrative |

**The sphere matters at the separations measured here.** The 2 Mb chain sits alone in a sphere of radius 249 nm (11.7 beads, volume density 0.3). Two random points in that sphere are 74,000 nm² apart in mean square, and that is about the most any pair can average (the wall is soft, so some beads sit outside the nominal radius and a pair can exceed it slightly). The measured control pair adds 106,000 nm² over the deletion line. In the source model the same 2 Mb is one of 35 copies in a much larger sphere, so its surroundings are other chromatin, not a wall. With `flank_kb=1000` the limit rises to 118,000 nm² at about twice the cost per step.

## The comparison study

`chromatin_studio/components/sox2_locus.py` (study `sox2_locus`). Cases: `extrusion` (cohesin and CTCF) and `bare`. Checks, all labelled experimental reference and all predictions:

| Check | Model quantity | Reference | Window |
| --- | --- | --- | --- |
| Contact decay exponent, 5–50 kb and 50–500 kb | Slope of P(s) at contact radius 3 beads | Micro-C slope (−1.15, −0.87) | ± 0.15 |
| Contact decay shape, 2 kb–1 Mb | RMS log₁₀ ratio after setting both to 1 at 10 kb | 0 | ≤ 0.15 |
| Distance-normalized map | Pearson r of log₂(observed/expected), 5 kb cells, 20–500 kb, within 500 kb of Sox2 | 1 | ≥ 0.3 |
| Insulation profile | Pearson r within 500 kb of Sox2 | 1 | ≥ 0.5 |
| Sox2–SCR contact over expectation | log₂(model / Micro-C) | 0 | within a factor 1.5 |
| Mean square distance added by 111 kb | Sox2–SCR pair minus the 14 kb pair, nm² | 56,600 nm² (Alexander) | ± 2 SE |
| Control pair against Sox2–SCR | Ratio of added mean square distances | 1.87 (Alexander) | above 1 |
| Median 2D distance, Platania labels | nm | 164 nm | ± 20% |
| Relaxation at 100 s | Fraction of the two-point plateau | 0.17 (Alexander) | within a factor 2; needs runs of 100 s or more |

The windows are stated before the runs and are not tuned. Contact radius 3 beads (64 nm) is the reported one; radii 1.5 and 2 are in each report's summary. Each report also says how well the model repeats itself (one half of the replicas against the other) for the map and the insulation profile, and gives the Sox2–SCR contact of every replica: a check is a test only when the model's own scatter is smaller than the window.

| Scale | What it is for | Settings | Cost |
| --- | --- | --- | --- |
| `smoke` | Does it run | 40 time units | seconds |
| `pilot` | Trial: does the pipeline work | dt 0.01, 10,000 units (34 s), 4 replicas, extrusion 16× compressed, reference engine | 8 runs, 48 min each on a cloud core |
| `standard` | Trial, longer. **Not research grade** (see below); kept for reproducing earlier reports | dt 0.01, 60,000 units (204 s), 8 replicas, extrusion 4× compressed | 16 runs, about 5 h each |
| `dynamics` | Trial of relaxation with extrusion at its physical speed, chain alone in its sphere | dt 0.004, 100,000 units (340 s), 6 replicas | 12 runs, about 19 h each |
| **`production`** | **The scale meant for results** | dt 0.004, extrusion at its physical speed, compiled engine, the locus plus 250 kb of chain per side among 10,500 inert filler beads (13,000 particles), 8 replicas (4 from a compressed start), a half-time-step case with 4 replicas, 500,000 units (1,700 s, 680 s of them burn-in) to start, extendable | 2 to 3 ms per step on a cloud core: about 4 days per replica per core for the first 1,700 s, twice that for the half-time-step case |

## What counts as a result (added 2026-12-25)

The owner asked for research-grade simulations and distrusts runs that finish fast. Every report of this study therefore carries a **label**, `research_grade`, `preliminary` or `smoke`, and its first finding states it. The label is the project's shared standard, computed by its one implementation, `chromatin_studio.sampling.grade` (standard version 1), and stored in the report as `summary["sampling"]` with every criterion, what was found and what was required. This study does not keep criteria of its own in place of it; `chromatin_studio/components/sox2_grade.py` only gathers what the standard asks for and adds three conditions that can lower the label and never raise it. A threshold is never changed to make a run pass.

| Criterion | Requirement | How this study measures it |
| --- | --- | --- |
| Relaxation time | Measured, and resolved by a run at least 10 times as long | 1/e time of the autocorrelation of the label pairs' **separation vectors** at 120–125 kb, the largest separation compared (`sampling.vector_relaxation`). A vector forgets its direction more slowly than a distance forgets its length, so this is the slowest quantity behind the checks |
| Burn-in | 5 or more relaxation times | Discarded time of each replica |
| Production | 10 or more relaxation times | Sampled time of the shortest replica |
| Replicas | 8 or more per case | Standard errors come from replicas |
| Stationarity | Second half against first half within 2 standard errors, corrected for 9 tested quantities (limit 2.8), and split R-hat at most 1.1 | Nine recorded series: ⟨R²⟩ at 125 kb, the five label-pair distances, contacts at 5–50 kb and beyond 50 kb, promoter–SCR contact |
| Starts | Two kinds of starting state agree within the same limit | Replicas 0–3 start from the equilibrated walk, replicas 4–7 from the same walk compressed to 0.6 of its size |
| Time step | A case at half the time step agrees within the same limit | Case `extrusion_half_dt`: dt 0.002 with the same reaction interval in steps, so half the reaction interval in time as well |
| System size | Larger system agrees within the same limit | Bare chain's ⟨R²⟩ at 125 kb against the 70,000-bead chain (`references/large-chain/`) |
| Precision | Standard error at most half the acceptance window, for every check | From the checks themselves |
| Provenance | Frozen merged source, seeds and engine recorded | From the run files |
| *Added:* extrusion speed | `time_compression` 1 | Faster extrusion changes how far a loop relaxes before it is released |
| *Added:* baseline time step | dt ≤ 0.004 | dt 0.01 was compared on a 600-bead chain only (below) |
| *Added:* surroundings | Bare chain's ⟨R²⟩ at 125 kb within 10% of the 70,000-bead chain | A z test passes trivially when both errors are large; the 2,000-bead chain alone reaches 65% at 125 kb and 18% at 500 kb |
| *Added:* bare chain as a companion case | 8 bare replicas, not shorter than the cohesin case; on ⟨R²⟩ at 125 kb itself: two kinds of start within 2 combined standard errors, second half against first within 2, split R-hat at most 1.1; standard error of the mean and of the start comparison at most 5% (half the 10% window); the large-chain reference research grade at 125 kb | The standard's rules for companion cases ([RESEARCH_GRADE.md](RESEARCH_GRADE.md), "Companion cases", clarified 2026-12-28). The bare chain relaxes more slowly than the cohesin case; burn-in 5 and production 10 of its own time are not required, because the size test needs an equilibrated mean with an honest error, and that is tested directly. Its own relaxation time is reported with the grade |
| *Added:* half-time-step case length | Not shorter than the main case | Same rules |

Each replica stores the separation vector of every label pair at up to 2,000 evenly spaced times (`vectors`) and block means of 22 scalar series (`series`). A report made from run files written before the vectors were stored takes the same relaxation time from the recorded two-point mean squared displacement (correlation = 1 − MSD/2⟨d²⟩; the two routes agree in a test). When the 1/e time is not reached, or the run is shorter than 10 of them, the criterion fails; a short run cannot pass by being too short to notice. A criterion that could not be assessed counts as not met. **No Sox2 report can be research grade today:** the 70,000-bead reference is itself preliminary at 125 kb (its saved runs hold about 1.5 relaxation times at 150 kb). The long clock run on the PC extends it; when its file states `"sampling": {"label": "research_grade", "largest_separation_kb": ...}` covering 125 kb, that condition is met.

**How long this takes.** The relaxation time at 125 kb is not yet measured in this geometry. A bare 2,000-bead chain gives 10.8 × s^1.89 time units between 5 and 20 kb (research-grade-standard work, same day); extrapolated to 125 kb that is about 33,000 units (112 s) if the 2 Mb sphere's cap applies and up to about 99,000 units (337 s) without it, 2.5 to 7.5 times the Rouse estimate used when `production` was first sized. Fifteen relaxation times per replica are then 500,000 to 1,500,000 time units, 4 to 13 days per replica on one core at the measured 2.9 ms per step, and the half-time-step case costs twice that per replica. `production` starts at 500,000 units and is extended from its checkpoints once the first stage has measured the time. Sixteen replicas plus four companion replicas are 2,400 to 7,300 core-hours: on six cores, 17 days at the low end and about 50 at the high end. The standard and the audit of every result are in [RESEARCH_GRADE.md](RESEARCH_GRADE.md).

**Why the earlier scales fail.** In the trial runs the 120–125 kb pairs still kept 60–85% of their separation vector after 16 s. A free 125 kb segment has a Rouse time of about 45 s with the large chain's statistics, and about 700 s at 500 kb. `standard` gives 20 s of burn-in and 184 s of sampling per replica with extrusion four times too fast, in a sphere that holds the 125 kb distance at 65% of its unconfined value.

**Surroundings.** The owner's decision of 2026-12-25 is to keep the 3 kT core and give a region of interest larger surroundings. The one shared way to do that is `chromatin_studio/surroundings.py` (inert filler beads in a larger sphere; influence-thread work, same day). Its sizing rule gives 12,518 particles for 125 kb; `production` uses 13,000 with a 2,500-bead chain. Filler removes the wall but is not chromatin. The rule's constant comes from preliminary runs, so the size is an estimate, and the surroundings criterion above is the test. **The comparison range of `production` is limited to 125 kb** (`long_range_kb`): the second contact-decay band is 50–125 kb and the map is compared to 125 kb. Reaching 500 kb needs about 25,000 particles or more and relaxation times near 700 s, which is beyond CPU runs of days.

**Engine and continuation.** `engine` is `numpy` (reference), `compiled` or `openmm` ([FAST_ENGINES.md](FAST_ENGINES.md)). On this model the compiled engine agrees with the reference engine: 16 replicas of 20,480 steps each, reaction interval 1, 16 and 64, largest difference 1.2 standard errors over bond length, bead mobility, loop size and radius of gyration (numerical check, extrusion 16× compressed so that the extruders step often; `tools/fast_engine/equivalence.py`). Speed on one cloud core at dt 0.004: 0.26 ms per step for 2,000 beads (reference engine 3.2), 0.66 for 4,000, 2.0 to 2.8 for 13,000 particles. The OpenMM engine runs the bare case only: its links have a cutoff and cannot start from the pre-grown loops; it has not been timed on a GPU for this model. With `checkpoint_dir`, each replica writes an exact engine checkpoint and its running sums every `checkpoint_minutes`; rerunning the command continues it, and a run with a larger `run_units` and the same `checkpoint_dir` extends the replicas. A stopped and continued replica gives the same output as an uninterrupted one (tested for the reference and compiled engines).

```sh
# the whole production scale: cohesin and bare chain with 8 replicas each (4 of them from a compressed start),
# and the half-time-step case with 4; analyze at any time, also while it runs
python -m chromatin_studio.components run sox2_locus --scale production --jobs 6 \
    --set checkpoint_dir='"<runs folder>/sox2-production/checkpoints"' --output <runs folder>/sox2-production/full
python -m chromatin_studio.components analyze <runs folder>/sox2-production/full
```

The run in progress uses a longer burn-in and run than these defaults, and a pinned code branch; its command is under "Continuing with a longer burn-in" below.

**Stage 1 (started on the owner's PC on 2026-12-25 from commit `012b1b0`).** Three replicas of the cohesin case and three of the bare chain, 500,000 units each: `--replicas 3 --set cases='["extrusion","bare"]'` with the same `checkpoint_dir`. Its purpose is to measure the relaxation time in the production geometry; its report says preliminary by design. The final length (`run_units`) follows from that time, and the full run above then continues those six replicas from their checkpoints and adds the others (seeds depend only on the case and the replica number, and the checkpoint signature of a plain-start replica is unchanged by the later code; tested). Two rules for continuing: the runner refuses to reuse an output folder whose recorded source differs, so a continuation with newer code takes a **new `--output` folder and the same `checkpoint_dir`**; and `analyze` may be run on any folder with newer code (it records that the code changed). That holds for newer *study* code only. A replica's exact checkpoint also records a hash of the engine sources (`checkpoint.SOURCE_MODULES`) and refuses to load when any of those files has changed, so the whole run is made from one pinned engine (see "The run branch" below).

**Reading a run that is still going.** `run_units` counts from the start and includes the burn-in: stage 1 is 200,000 units of burn-in and 300,000 sampled, 125 million steps per replica. Nothing is written to the output folder during the burn-in. After it, each replica replaces its `raw/<case>-r<N>.partial.json` every 500 samples (6,400 time units, a little over an hour at the PC's speed), and both `analyze` and the reader below use those files.

```sh
python tools/calibration/sox2-locus/relaxation_peek.py <runs folder>/sox2-production/stage1
```

The reader is one file with no imports from the repository, so a copy of it can be run next to jobs started from an older checkout without touching that checkout. It prints the autocorrelation of the label pairs' separation vectors at the recorded lags and its 1/e time, the same number the report's label uses for these run files (tested), and writes nothing. On Windows a file held open cannot be replaced, and the job replaces its partial file; the reader opens the files with full sharing so that it cannot make a save fail (that Windows path was not exercised in the cloud session that wrote it). Its output is an in-progress reading, preliminary by definition. The recorded lags end at 64,000 time units, so a relaxation time above that shows only as a lower bound until a replica is analyzed with stored vectors.

With `--tracks <checkpoint_dir>` the reader uses the separation vectors that every replica keeps in its sums file, at every sample: the autocorrelation is then known at every lag up to half the sampled time, with the standard's own estimator (tested to give the same number as `sampling.vector_relaxation`). That form needs numpy.

**First reading (2026-12-28 04:08 UTC; preliminary, in progress, not a result).** Three replicas per case, 70,400 time units sampled each after 200,000 of burn-in. The 14 kb pair reaches 1/e after 2,944 units (10 s) on the bare chain and 4,197 units (14 s) with cohesin. The pairs 120 to 125 kb apart have not reached 1/e at the largest recorded lag, 64,000 units (218 s): the correlation there is 0.68 on the bare chain and 0.40 with cohesin, from 500 samples per replica at that lag. By extrapolation the time is roughly 70,000 to 90,000 units (240 to 310 s) with cohesin and 150,000 to 250,000 units on the bare chain, whose 14 kb time is 1.9 times the law measured on the 2,000-bead chain without filler. Sized from 80,000 units, a replica needs 400,000 units of burn-in and 800,000 sampled; stage 1's 200,000-unit burn-in is too short.

**Second reading (2026-12-28 17:02 UTC; preliminary, in progress, not a result).** 140,800 time units sampled per replica. With cohesin the pairs 120 to 125 kb apart reach 1/e for the first time inside the recorded lags: 53,616 units (182 s), not resolved, since a replica has sampled 2.6 such times and 10 are required (correlation 0.52, 0.48 and 0.31 at lags of 25,600, 38,400 and 64,000 units). On the bare chain they have not reached 1/e: 0.70, 0.64 and 0.52 at the same lags, which extrapolates to roughly 110,000 to 130,000 units (370 to 440 s). The 14 kb pair: 3,981 units (14 s) with cohesin, 1,966 (7 s) bare (2,944 in the first reading: that curve is flat near 1/e, so its crossing moves easily). The first reading's extrapolation for cohesin (70,000 to 90,000) was high; three replicas with under three relaxation times each still leave the time uncertain by tens of percent. **Run length chosen from it, with margin:** burn-in 500,000 units (where stage 1 ends; 9 of the measured times, and 5 of any time up to 100,000) and `run_units` 1,300,000 (800,000 sampled: about 15 of the measured times, and 10 of any time up to 80,000), 4,400 s per replica. `run_units` can be raised later if the time resolves higher. The full set at that length (16 replicas and the four half-time-step replicas, which cost double) is about 5,700 core-hours at the PC's recent pace of about 380 steps per second per replica, of which stage 1 will have done about 550: five to six weeks on six cores. The owner approved the full set on 2026-12-28 (decision card, option "Run the full set").

**Third reading (2026-12-29 17:03 UTC; preliminary, in progress, not a result).** 281,600 time units sampled per replica, still the three stage-1 replicas per case. Pairs 120 to 125 kb apart, correlation at lags of 25,600, 38,400 and 64,000 units: 0.60, 0.54 and 0.38 with cohesin, 0.65, 0.59 and 0.50 on the bare chain. Neither has reached 1/e (0.37) inside the recorded lags; a short extrapolation gives about 67,000 units (230 s) with cohesin and about 140,000 on the bare chain. The 14 kb pair: 4,037 units with cohesin, 1,811 bare, both resolved. The three readings put the cohesin time near 80,000, 54,000 and 67,000 units: the tail of the curve is still noisy with three replicas. The chosen run length holds: the 500,000-unit burn-in is 5 times any relaxation time up to 100,000 units, and the 800,000 sampled units are 10 times any up to 80,000; `run_units` is raised later if the eight replicas resolve the time above that.

**Stage 1 as a whole (ended 2026-12-29 19:52 UTC; preliminary, as designed).** Reported from the PC: three replicas per case, 300,000 units sampled each after 200,000 of burn-in; the report grades itself preliminary (burn-in 3.1 and sampled time 4.7 relaxation times, 3 of 8 replicas, drift between the halves z 4.6 against a limit of 2.8, bare chain against the 70,000-bead chain z 2.9, precision ratio 1.24 against 0.5). Four of ten checks pass at that level and none is a result. One failure will not go away with sampling: the contact decay exponent at 5 to 50 kb is -1.82 ± 0.008 with cohesin against Micro-C's -1.15, at separations that relax in a small fraction of the sampled time. The cause is the bare 1 kb chain, as far as these runs can tell (three replicas per case, preliminary): without cohesin the exponent at 5 to 50 kb is -2.12, -2.08 and -1.95 at contact radii 1.5, 2 and 3 (errors under 0.01), and -1.50 at 50 to 125 kb at every radius, the pattern of a chain with excluded volume at short separations that becomes ideal at longer ones. Cohesin changes 5 to 50 kb by 0.13 to 0.20 only (-1.92, -1.91, -1.82) and acts at 50 to 125 kb (-0.85, -0.89, -0.96 ± 0.11 to 0.14; Micro-C -0.78). So the miss is not sampling, not the contact radius within 1.5 to 3, and not cohesin. Part of the steepness comes from the surroundings (next paragraph); the rest is in the reference chain too. Not settled: which property of the chain is responsible for that rest (the soft core at this density, or the structure missing inside a 1 kb bead); the matched 1 kb and 200 bp chains of the contact calibration are the next evidence. Nothing in the production set is fitted to contacts, and a change of the polymer model would be the owner's decision.

**The surroundings swell the chain: the production set is paused (2026-12-29; preliminary numbers, a finding about the design).** Stage 1's bare chain, among 10,500 free filler beads, against the 70,000-bead reference chain (all chain, same density, no filler), mean square distance in bead units:

| separation (beads) | 5 | 10 | 20 | 50 | 100 | 125 |
|---|---|---|---|---|---|---|
| bare chain among filler beads (3 replicas) | 7.71 | 18.09 | 41.16 | 113.98 | 224.8 | 272.4 |
| reference chain | 7.48 | 16.94 | 36.88 | 98.7 | 199.9 | 249.3 |
| ratio | 1.03 | 1.07 | 1.12 | 1.16 | 1.12 | 1.09 |

The three replicas agree within 1% up to 50 beads, and those separations relax in a small fraction of the sampled time, so this is not sampling. The exponent of the distance at 5 to 50 beads is 1.17 against the reference's 1.12, and the contact slope at radius 1.5 is -2.12 against the reference's -1.84 (the reference is itself steep and not ideal below about 50 beads). Reading: free beads do not screen a chain's excluded volume the way surrounding chain segments do, so the chain is somewhat swollen (5 to 7% in distance). The study's own rule (`surroundings`: within 10% at 125 kb) passed at 9%, and the size test of the standard stood at z = 2.9 with three replicas; with eight replicas a 9% difference fails it clearly. **In these surroundings no Sox2 report can become research grade**, and the distance comparisons carry that bias. The rule tested one separation only; the short separations were not compared before the set was started, and should have been. The owner was asked on 2026-12-29 whether to pause and rebuild the surroundings from filler chains (recommended), run on as it is, or stop; the PC was asked to pause the set in the meantime (it resumes from its checkpoints). Other studies that use `surroundings.py` are affected in the same way.

**Filler chains in place of free beads: an option, and a short check (2026-12-29; a mechanism check, not a result).** `chromatin_studio/surroundings.py` can now join the filler into inert chains (`chain_beads`), and the study passes it through as `surroundings_chain_beads` (`None` in every scale, so nothing that exists changes: free-bead runs keep their configuration, their seeds and their checkpoint signature). A filler chain is a plain bead-spring chain of the engine's protein-chain kind: same bead size, soft core and diffusion per bead as chromatin, softer bonds (stiffness 20 against 200, so its bonds are 1.09 ± 0.23 long against 1.00 ± 0.08), no bending term, no binding. The number of filler beads becomes the largest whole number of chains (10,500 beads are 105 chains of 100).

Five single runs of the production bare chain, cloud CPU, compiled engine, 9,700 time units each, same sphere and particle count; mean square distance over the window 2,000 to 9,700 units, as a ratio to the 70,000-bead reference chain:

| separation (beads) | 2 | 5 | 10 | 20 | 50 |
|---|---|---|---|---|---|
| among 10,500 free beads | 1.006 | 1.028 | 1.072 | 1.144 | 1.205 |
| among filler chains of 20 | 0.998 | 0.997 | 1.007 | 1.033 | 1.041 |
| among filler chains of 100 | 0.999 | 1.000 | 1.014 | 1.042 | 1.024 |
| among filler chains of 500 | 0.999 | 1.001 | 1.017 | 1.053 | 1.080 |
| no filler: one 13,000-bead chain fills the sphere | 1.001 | 1.005 | 1.021 | 1.052 | 1.077 |

How far this can be read. Up to 5 beads the chain relaxes many times inside the window, and there the answer is clean: among filler chains of any tested length the chain matches the reference within 0.3%, among free beads it is 0.6% (2 beads) and 2.8% (5 beads) too large, as in stage 1 (0.7% and 3.1%). At 10 to 50 beads no run is equilibrated: the free-bead run stands 0.4%, 2.5% and 4% above its own long-run values of stage 1, so every row is probably a few percent high there. What the table does show at those separations is the comparison between rows at equal times: the chain among filler chains of 20 to 500 beads behaves like part of one chain that fills the sphere (within about 2 standard errors), and both lie 5 to 16% below the chain among free beads. One run per case; the errors (0.2 to 1.6%, from six blocks) understate the uncertainty beyond 10 beads; 100 and 125 beads are not readable at this length. Raw series and scripts: project files, `sox2-locus/filler-chains-2026-12-29/` (not in the repository).

**What it does not settle,** and what a check on the PC has to show before a new production set: agreement with the reference at 20 to 125 beads once equilibrated (the bare chain's first days of a new set, or a shorter set of bare replicas first), and which chain length to use. The lengths tried are indistinguishable so far. Proposed: 100 beads (105 chains; a filler chain then relaxes as fast as the 100 to 125 kb pairs of the locus, so the surroundings are equilibrated by the same burn-in, and it is long enough by the usual argument that a chain of N segments is screened by surrounding chains longer than about the square root of N). The whole-sphere chain's 2 to 8% above the reference at 10 to 50 beads in this table is a start-up overshoot that was still decaying (next paragraph).

**The two engines give the same chain (2026-12-29; a mechanism check, not a result).** The size test compares a chain from the compiled engine with a reference from the native OpenMM engine, so the swelling could in principle have been a difference between engines. It is not. (1) Forces: on one dense configuration (the 13,000-bead chain above after 10,000 time units) the compiled kernel and native OpenMM on its Reference platform reproduce the reference engine's forces to 1e-16 of the largest force, and the CPU platform, which computes forces in single precision, to 4.5e-7. (2) Update: all three move the particles by the same rule, x + dt·D·f + sqrt(2·D·dt)·N(0,1), with one substep at dt 0.004. Equal forces and an equal update make them the same random process apart from the random numbers and rounding. (3) Statistics, as a cross-check: a 4,000-bead bare chain alone in its sphere, continued from three common states by one native run (CPU platform) and two compiled runs each, 3,000 time units, new noise. Mean square distance, native over compiled, at 1 / 2 / 5 / 10 / 20 / 50 / 100 beads: 1.0000 / 1.0003 / 1.0014 / 1.0015 / 0.998 / 0.998 / 1.000, with standard errors of 0.01 / 0.05 / 0.2 / 0.5 / 0.9 / 1.2 / 1.1% (understated at 50 and 100 beads). Because both engines start from the same states, the comparison does not need an equilibrated chain. Not covered: the CUDA platform in mixed precision, on which the reference was run; cohesin; filler. The whole-sphere chain's excess over the reference in the table above was a transient: by windows of the same run it fell from 1.048 to 1.012 at 10 beads, 1.095 to 1.026 at 20 and 1.125 to 1.017 at 50, still falling at the end, while the free-bead run stayed at 1.08 / 1.14 / 1.22. A second, larger sample of the reference chain (the 150 kb clock run's frames, preliminary, no errors given) puts stage 1's bare chain 6.9 / 11.3 / 15.9 / 13.7% above it at 10 / 20 / 50 / 100 beads. The swelling among free beads stands. Scripts and series: project files, `sox2-locus/engine-check-2026-12-29/`.

**Plan for the check on the PC, if the owner chooses to rebuild the surroundings (nothing of it has been started).** The lesson of stage 1 is to compare at every separation before committing weeks, and to say beforehand what passes.

1. *Cases*, all bare, `production` geometry, compiled engine from one pinned commit of main: the chain among filler chains of 100 (`--set surroundings_chain_beads=100`, four replicas, two from each kind of start); and, as a reference from the same engine and sphere, one 13,000-bead chain without filler (two runs with the small driver of the cloud check, since the study has no such case). Six processes, the PC's six cores.
2. *Length*: 300,000 time units per replica, about four days (stage 1's length). That is 5 + 10 relaxation times for pairs up to about 50 beads if the bare chain relaxes as in stage 1 (to be measured in the run itself), and a first reading at 100 to 125 beads.
3. *Read without stopping* after one, two and four days: the table of mean square distance at every recorded separation (1 to 125 beads) per replica, against the 70,000-bead reference with its error and against the whole-sphere chain.
4. *Passes* if, from 2 to 50 beads, the mean over replicas is within 3% of the reference and within two standard errors of the whole-sphere chain, with the two kinds of start agreeing; the 100 to 125 bead reading must not contradict it (the standard's own size test at 125 kb is applied by the full set, with eight replicas and a graded reference). *Fails* otherwise: no set is started, and the next candidates are longer filler chains or more real chain.
5. *If it passes*, the four replicas are the first four bare replicas of the new set (same model, same checkpoints), so the check costs the set no time; the full set then runs as approved, bare chain first, about 36 days in all. The relaxation time is measured again in these surroundings before the run length is fixed.

**Continuing with a longer burn-in.** A run with the same `checkpoint_dir` and a larger `burn_in_units` continues each replica's trajectory and starts its sums again, provided the replica has not yet passed the new burn-in. The samples taken so far are set aside in the checkpoint folder as `<replica>.sums.burn<steps>.npz`, not deleted, and the run file lists the earlier burn-in (`burn_in_extended_from_units`). Sampling draws no random numbers, so the continued replica is the one that a start with the longer burn-in would have given (tested for the reference and the compiled engine: identical output). No simulated time is lost; only the samples before the new burn-in stop counting. After stage 1 has ended at 500,000 units, the approved full set is one command, run from the run branch below and not from `main`. It continues the six replicas and starts the other ten and the four half-time-step replicas:

```sh
python -m chromatin_studio.components run sox2_locus --scale production --jobs 6 \
    --set burn_in_units=500000 --set run_units=1300000 \
    --set checkpoint_dir='"<runs folder>/sox2-production/checkpoints"' --output <runs folder>/sox2-production/full-b
```

After an interruption the same command, from the same commit, with the same two folders, continues every replica from its last checkpoint (at most `checkpoint_minutes`, 20, are lost). Never start it while processes of an earlier start are still alive: nothing stops two processes from writing the same replica's checkpoint.

**Hand-over check first.** Because of the job order below, the six stage-1 replicas continue last, weeks into the run, and a problem in loading them would show only then. So before the full command, let each of them take one sample past the new burn-in, which loads its checkpoint, sets the old samples aside and saves again (about a minute):

```sh
python -m chromatin_studio.components run sox2_locus --scale production --replicas 3 --jobs 6 \
    --set cases='["extrusion","bare"]' --set burn_in_units=500000 --set run_units=500012.8 \
    --set checkpoint_dir='"<runs folder>/sox2-production/checkpoints"' --output <runs folder>/sox2-production/handover
```

It must report six results and no failed job, and the checkpoint folder then holds a `.sums.burn50000000.npz` next to each of the six. The full command later extends these replicas from there (rehearsed at small size on 2026-12-29: identical to a straight run).

**Order of the jobs.** There are 20 jobs for 6 workers, and the half-time-step replicas take twice the steps of any other. In plan order they would start last and run on four workers while two stood idle: about 46 days at the PC's pace, against 36 with a good order. The study tells the runner the order (`job_order`), and the `production` scale sets it with `start_order`, a list of groups of jobs in the order they start (a case id, optionally with `:begun` for replicas that have a checkpoint or `:fresh` for those that have none): the bare chain first (begun, then fresh), then the half-time-step replicas, then the cohesin replicas (fresh, then begun). Only the order changes; a replica's seed follows its case and number, `start_order` is not part of what a checkpoint must match, and a replica's result is the same in any order (rehearsed: identical output).

*Why the bare chain goes first.* The cohesin speed and residence time are set in simulation units from the 1 kb clock (3.40 ms per unit, preliminary; `KB1_CLOCK`), and the owner will decide about that clock after the long clock run. If the clock moves, the cohesin replicas run so far correspond to a different cohesin speed in bp/s (the processivity in kb is unchanged), while nothing in the bare chain depends on the clock. With this order the first cohesin job starts about six days in instead of at once, and the set takes the same 36 days. The set was first started on 2026-12-29 19:54 UTC with the cohesin jobs first (`5845924`); the reorder (`2ff1afc`, new output folder `full-b`, same checkpoints) has been running since 20:14 UTC, as reported from the PC: the six bare replicas 0 to 5 first, all saving, no checkpoint refused. About 19 minutes of the first start were lost; its checkpoints are used when those jobs come up again.

**The run branch: one pinned engine for the whole run.** Stage 1 was started from `012b1b0`. Engine files have changed on `main` since then (the compiled engine gained a compiled mark-well curvature and a verification stream, the reference engine a warning and an unsorted pair list for mark spreading). None of that is reached by a case of this run, which has no marks and no chromatin attraction, but the checkpoint's hash covers the whole files: `main` refuses the stage-1 checkpoints (`CheckpointMismatch`; tried on 2026-12-28), and `012b1b0` itself cannot lengthen a burn-in. The branch `claude/sox2-production-run-1798477620` (commit `2ff1afc`; earlier `ccded22`, then `5845924` with the job order) therefore keeps every engine file of `012b1b0` byte for byte (same `checkpoint.source_hash()`, `f41661db…`) and takes only the study from `main`: `sox2_locus.py`, `sox2_grade.py`, `run_sizing.py`, the test and the reader, and the runner's job order. It is for running, never for merging. Run the continuation, the remaining replicas and every restart after a crash from a checkout (or `git worktree`) of that commit, and leave it there until the run is over; a run that takes weeks must not follow `main`, or the next engine change would again stop every replica at its next restart. Analysis (`analyze`) can use any later code.

*Rehearsal (2026-12-28, cloud session, compiled engine, `production` scale with all 13,000 particles, one replica of `extrusion` and of `bare`, 41,600 steps; a numerical check of the mechanism, not a result).* A stage written by `012b1b0` (burn-in 38.4 units, run 102.4) and continued on the run branch with burn-in 102.4 and run 166.4 gives every observable identical to `012b1b0` run straight through with those settings; only wall-clock fields and the bookkeeping keys differ. `tests.test_sox2_study` passes on the branch (15 tests at `5845924`). The full form was rehearsed the same way on 2026-12-29: the command above at that small size, 8 + 8 + 4 replicas continuing from checkpoints that `012b1b0` wrote (and that a refused attempt from `main` had already touched), cut off once by the session's time limit and resumed with the same command. All 20 jobs finished, the two continued replicas again equal `012b1b0` run straight through, and the report graded itself preliminary, as it must at that length. A further small run with the job order showed the half-time-step replica starting first and the continued replicas last, with output identical to the plan-order run.

**The sticky case is on hold.** `extrusion_ep` puts the baseline's enhancer–promoter attraction (4.8 kT at radius 2) on the Sox2 promoter and the two SCR elements. That depth is 12.8 times the limit above which attracting soft-core beads can collapse into one bead's volume (`chromatin_studio/stability.py`; whether it happens in a run is untested). The case is in no scale's defaults and has not been run at length; do not run it for a result before that is settled. Stage 1 and the `production` cases (`extrusion`, `bare`, `extrusion_half_dt`) have no chromatin attraction at all.

The trial commands below remain for reproducing earlier reports.

"Compressed" means leg speed and unloading are multiplied together, so loop sizes are unchanged but loops turn over faster relative to chain motion than the clock allows. At the physical ratio a cohesin stays 273 s (80,000 units), so a contact map needs far longer runs than distances do; that is why the map and the dynamics have separate scales. dt 0.01 against the baseline's 0.004: ⟨R²(s)⟩ of a bare 600-bead chain agrees within its noise at every separation from 1 to 100 beads (2 seeds each, 3,000 units; 1.028 against 1.027 at s = 1, 16.8 ± 0.6 against 17.0 ± 0.9 at s = 10).

```sh
# trial scales (preliminary by construction)
python -m chromatin_studio.components run sox2_locus --scale standard --jobs 8 --output <outside the repository>
python -m chromatin_studio.components analyze <that folder>
# the same with the locus inside a 4 Mb chain (about twice the cost):
python -m chromatin_studio.components run sox2_locus --scale standard --jobs 8 --set flank_kb=1000 --output <another folder>
```

## Preliminary trial run (2026-12-25): not a result

**Preliminary.** This run fails all of the criteria above: 34 s per replica with the first quarter discarded, extrusion 16 times too fast, dt 0.01, 4 replicas, and a sphere that holds the 125 kb distance at 65% of its unconfined value. It shows that the pipeline works and what limits it. None of its numbers is a result, including the checks that pass.

What ran: the `pilot` scale in a cloud session on 4 CPU cores with the NumPy engine (no GPU, no OpenMM). Four replicas with cohesin and CTCF and four of the bare chain, 10,000 time units each (34 s at the 1 kb clock), first quarter discarded, extrusion 16× compressed. 48 and 40 min per run. The runs were made from commit `4bdaedd`; the analysis code changed afterwards (the simulation code did not), which the report records as "source changed since the run". The report is in `docs/paper/data/component-sox2_locus.json`; the raw runs (9 MB) are not in the repository.

**Preliminary: 4 of 9 checks pass, and no check is a research-grade comparison. The pipeline works end to end; the run is too short and its sphere too small to test anything specific to this locus.**

| Check | Model (cohesin and CTCF) | Reference | Result |
| --- | --- | --- | --- |
| Contact decay exponent, 5–50 kb | −1.50 ± 0.10 | −1.15 | Fails, too steep |
| Contact decay exponent, 50–500 kb | −0.43 ± 0.04 | −0.87 | Fails, too flat |
| Contact decay shape | 0.21 | ≤ 0.15 | Fails |
| Distance-normalized map, r | 0.08 | ≥ 0.3 | Fails, but not yet a test |
| Insulation profile, r | 0.44 | ≥ 0.5 | Fails, but not yet a test |
| Sox2–SCR contact over expectation | 11.1 | 9.5 | Passes, but not yet a test |
| Mean square distance added by 111 kb | 35,000 ± 12,400 nm² | 56,600 ± 12,100 nm² | Passes, at the low edge |
| Control pair against Sox2–SCR | 2.3 | 1.9; above 1 required | Passes, but not yet a test |
| Median 2D distance, Platania labels | 165 ± 20 nm | 164 nm | Passes |
| Relaxation at 100 s | not reached (lags to 16 s) | 0.17 | Not tested |

How to read it:

1. **Four checks are not tests at this run length.** One half of the replicas against the other gives r = 0.04 for the map and 0.24 for the insulation profile, below the pass marks. The Sox2–SCR contact of the four replicas is 0, 3.7, 19.5 and 21.2 times expectation. In the bare chain, where the three tracked pairs are equivalent, the control pair still comes out 2.0 times farther than the Sox2–SCR pair, so the 2.3 with cohesin is within the scatter. A replica holds about one relaxation time of a 125 kb segment; the `standard` scale simulates 14 times longer in total.
2. **The contact decay fails the same way with and without cohesin** (bare chain: −1.53 ± 0.05 and −0.36 ± 0.09). It is a property of the chain and its sphere, not of the extruders. Below 10 kb the 1 kb chain has too many contacts, which is the mismatch already found against the nucleosome-resolution reference. Beyond 50 kb the sphere flattens the curve.
3. **The sphere sets the distances at 125 kb.** Beads 125 kb apart average 69,000 nm² with cohesin and 73,500 nm² without, against 74,000 nm² for two random points in the sphere. Averaged over every pair of the window, 111 kb adds 57,900 ± 800 nm² (62,500 ± 5,100 bare). The three measured pairs add 56,600, 78,600 and 106,000 nm². The model's average agrees with the Sox2–SCR pair, but it cannot reach the control pair in this sphere, and the agreement is set by the sphere's size: the 70,000-bead bare chain is 113,000 nm² apart at 125 kb, so an unconfined bare chain would add about 100,000 nm² over 111 kb, well above the measured 56,600. The "passes at the low edge" of the table is therefore an artefact of the small sphere. `production` removes the wall with surroundings.
4. **Cohesin with CTCF sites from ChIP-seq does raise the Sox2–SCR contact**, from 1.4 times expectation (bare, pooled) to 11.1 (Micro-C: 9.5), with no enhancer–promoter attraction. Given the scatter in point 1 this is a direction, not a number. Mean loop size 180 kb.
5. **Dynamics.** Above its 14 kb pair, the model's Sox2–SCR separation has reached 39% of its plateau at 16 s (bare chain; 45% with compressed extrusion). The measurement at 20 s is 4% above the deletion line and 15% without the subtraction. The model is faster by either reading, but because the 14 kb line shows the same slow curve as the others, the difference cannot be assigned to the clock.

![Preliminary trial run against the data](paper/figures/cal-sox2.svg)

## The contact-to-activity rule (Zuin 2022)

The engine's regulatory regions multiply a promoter's on rate while an enhancer touches it. Averaged over contacts this makes the on rate linear in contact probability (fast contacts) or the mean expression linear in it (slow contacts). Fitted to the 139 full-SCR cell lines of Zuin 2022, both are clearly worse than a sigmoidal rule: AIC 38 and 110 above the best, against 0 and 0.8 for the authors' regulatory-steps model and a Hill function ([`references/zuin2022/README.md`](../references/zuin2022/README.md), `chromatin_studio/contact_response.py`, `tools/calibration/zuin2022/fit_response.py`). This is a mean-field comparison of response functions; no simulation was run for it.

**The regulatory-steps rule is now an option in the engine** (2026-12-25, after the fit): `contact_response: "steps"` on an enhancer region, with `regulatory_steps`, `step_forward_rate` and `step_backward_rate` (see CONTRACT.md and paper Section 7). The linear rule stays the default, so no existing model or seed changes. It was chosen over a Hill function because it has a mechanism (the enhancer drives several reversible steps at the promoter while in contact) and separates contact time from contact frequency; the data do not tell the two apart. The fit gives the number of steps and the ratio of the two rates (published: 5 steps, ratio 13.6), not the absolute rates, and the engine has not yet been run against the Zuin lines. The Sox2 preset still uses the linear rule.

## Limits

- No parameter is fitted here, and none should be until the contact-distance work on the 1 kb mechanics is settled (thread "Fix 1 kb contact distance mismatch"); contact-map results are provisional until then.
- Lengths and times rest on `KB1_CLOCK`, which needs review (1.9–4.0 ms per unit between the two halves of its own data) and is preliminary under [RESEARCH_GRADE.md](RESEARCH_GRADE.md): the 515 kb scale it was fitted on had not relaxed in the 70,000-bead run, and the same fit on the last quarter of its frames gives a time 14% longer than on the first, so the range reaches 4.7 ms (2026-12-25).
- Micro-C gives relative contact frequencies; its capture radius is unknown.
- The deletion-line subtraction assumes the same offset in every cell line.
- One isolated 2 Mb chain; no neighbouring chromatin, no A/B compartment forces, no transcription-dependent forces.
- The capture rule for CTCF is an assumption; neither of its two numbers has been varied yet.

## Next

1. **Long runs on the home PC (CPU):** `standard` (16 runs of about 5 h on one core each), then the same with `--set flank_kb=1000` (about 10 h each), then `dynamics`. These decide the map, insulation, Sox2–SCR contact and control-pair checks, and show how much of the distance result is the sphere.
2. Run the engine with the regulatory-steps rule on a model of the Zuin reporter domain (chromosome 15, SCR at many positions), to test it beyond the mean-field fit and to set its absolute rates.
3. **Owner's choice:** how to give the locus real surroundings beyond 4 Mb. The engine's limit is 4,000 chromatin beads; the 70,000-bead geometry used for the clock has no cohesin or CTCF in its runner.
4. After the long runs: vary the two numbers of the CTCF capture rule, add the E–P attraction case, and only then consider fitting anything. No fit before the short-range contact excess of the 1 kb chain is settled.
5. Data still to get: Region Capture Micro-C of the Sox2 region (Goel 2023, mm39), an H3K27ac track to check the enhancer positions, and a tracking data set with a measured localization error for dynamics (the Fbn2 data of Gabriele 2022 has one; Alexander 2019 does not separate it).
