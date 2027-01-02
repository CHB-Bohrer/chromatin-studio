# Mach et al. 2022: two loci 150 kb apart, tracked in living cells

Mach et al. (2022, Nat Genet 54:1907-1918, doi:10.1038/s41588-022-01232-7, CC BY 4.0)
put a TetO and a LacO array 150 kb apart into a 560 kb domain without genes on mouse
chromosome 15 (the domain Zuin et al. 2022 used, see `../zuin2022/`) and followed their 3D
distance in embryonic stem cells every 30 s for 3 h, with and without flanking CTCF sites
and with cohesin present or degraded (RAD21, dTAG-13 for 2 h).

The cells without cohesin are the counterpart of the bare chain the 1 kb clock is fitted
with. The owner chose on 2026-12-25 to add this pair as a second clock data set, because
the Fbn2 pair (515 kb) had not relaxed in the 70,000-bead run (paper Section 11).

| File | What it holds | Made by |
| --- | --- | --- |
| `mach2022-150kb-summary.json` | Per condition: number of frames, mean, median and mean-square distance. The same-locus control that measures the localization error. Radial MSD curves (the authors' ensemble curves and the mean over tracks). Micrometres; the error is **not** subtracted | `tools/calibration/mach2022/summarize_source_data.py` |

**What this is and is not.** A summary of the paper's Source Data workbooks (PubMed
Central open-access set, PMC9729113), not the trajectories. The trajectories are at
doi:10.5281/zenodo.6627715 and have not been inspected. The authors' ensemble curve for
cells without cohesin and the mean over tracks in another panel differ by 25 to 45% at
30 s, so a clock fit should start from the trajectories and apply one estimator to data
and simulation alike.

**First look (2026-12-25, preliminary, no fit).** With the control's mean-square error
(0.0227 µm²) subtracted, the mean-square distance is 0.170 µm² without CTCF sites and
0.153 µm² with them. The 70,000-bead chain has 298 bead units squared at 150 beads
(`../large-chain/chain-70k-statistics.json`), so these distances imply 23.9 and 22.7 nm
per bead, against the working 21.3 nm. `tests/test_mach2022_reference.py` repeats this
arithmetic. No time has been fitted.

**The fit (added 2026-12-25).**
`tools/calibration/mach2022/analyze_150k.py --traj PARTS --traj PARTS --out FOLDER` fits a
length and a time per reduced unit to this summary from saved frames of the 70,000-bead
chain: the length from the mean-square distance with the control's error subtracted, the
time from the radial MSD, with the same error added to the simulated distances so that data
and simulation pass through one estimator. It fits both conditions without cohesin, the
authors' ensemble curve as well, and repeats the fit with the error scaled by 0.75 and
1.25. `tests/test_clock_150k.py` checks that it recovers a known length and time from
synthetic frames. Whatever it returns from the present frames is preliminary: they cover
about 1.8 relaxation times of the 150-bead vector (an extrapolated figure;
`jusuf2026-clock/sampling_70k.py --sep 150` measures it).

*Which pairs (added 2027-01-01).* By default the fit counts every pair along the chain,
wherever it sits in the sphere. Pairs near the wall are shorter
(`jusuf2026-clock/wall_profile.py`), so `--inner-fraction 0.2` counts a pair only while the
bead midway along the chain between its two beads lies in the inner fifth of the sphere's
volume (the definition shared with docs/SOX2_LOCUS.md); the report then gives both mean-square
distances and fits the counted pairs. Which pairs to compare with the measurement is the
owner's choice; the default and every recorded number are for all pairs.

**Result on the saved 70,000-bead frames (owner's PC, 2026-12-25, code 7348fd1). Preliminary.**
The 150-bead vector keeps 0.44 of its correlation at the longest lag (124,900 time units):
relaxation time above 125,000, unresolved. Length 23.90 nm (23.61 to 24.23) without CTCF
sites and 22.69 nm (22.36 to 23.00) with them; halves of the frames 23.82 and 23.99 nm.
**No usable time.** Fits ran to the smallest testable time (2.4 ms with the 30 to 300 s
window); the one interior optimum, 1.59 ms (ensemble curve, 30 to 150 s), is not a clock:
the curve rises as lag^0.2, so time goes as amplitude^5; 45% of the value at 30 s is
localization error; and the measured distance spreads more than a Gaussian chain with
Gaussian error can (2 Var(d) = 0.077 and 0.083 µm² measured, 0.054 and 0.049 µm² in the
simulated distances with the same error, read from the frames at code fee112b: 44% and 68%
more), so the measured curve ends above any level the model reaches (`plateau` in the
script's report). Next step that
can separate the causes: the deposited trajectories with one estimator for data and model.
The deposit is one file, `Mach_et_al_NG_2022.zip` (139,210,096 bytes);
`tools/calibration/mach2022/inspect_tracks.py --zip PATH --download` fetches it with a
checksum and lists its contents (not in the repository).

**The deposited tracks (listed on the owner's PC, 2026-12-26).** 564 files, 434 MB unpacked.
`two_colors/` holds 108 tables of the two-label pair, one row per frame: `x, y, z` (the vector
between the labels, µm), `frame`, `cell`, `track`, `uniqueid`, `distance`, `sigma_x, sigma_y,
sigma_z, sigma_d`, `chromatic_correction`, `filename`; clone and minutes of dTAG treatment are
in the file name (`..._two_colour_1B1_0min_1_...`). `multi-operators/` holds single-label
tracks with and without correction for cell motion (227 files each), not used here.

`tools/calibration/mach2022/analyze_tracks.py --zip PATH --out FOLDER` reads the two-colour
tables straight from the zip and describes each clone and treatment: which published
condition it reproduces (frame count and mean distance), the variance of the distance split
into within and between tracks, how non-Gaussian the vector is, the mean square by half hour
of the movie, and the vector and radial MSD, pooled and as a mean over tracks. Nothing is
fitted. `analyze_150k.py --tracks-report FOLDER/tracks-150kb-report.json` then fits a time
from the **shape** of the vector MSD: `MSD_vector = 2<R²>(1 − C(lag)) + 2<e²>`, so the measured
`1 − C` is compared with the simulated vector's autocorrelation and no bead length or
distance distribution enters. On synthetic data it recovers a known time within 10%
(`tests/test_clock_150k.py`, `tests/test_mach2022_tracks.py`).

**What the tracks show (owner's PC, 2026-12-26, code f2a37b2; a description, preliminary).**
Groups: 1A2 = no CTCF sites, 1B1 = CTCF sites (matched to the published conditions by frame
count and mean distance after 120 min of dTAG; the deposit has 4% to 6% more frames), and a
third clone 1F4. The vector is 2.0 to 2.7 times wider along z than along x or y in mean
square (4.9 times in untreated 1B1); the z excess (0.036 to 0.068 µm²) is larger than the
whole same-locus control (0.023 µm²). **Use x and y for anything quantitative.** In-plane
length, isotropic pair assumed, no error removed: 21.9 nm (1A2), 19.8 nm (1B1), 22.9 nm
(1F4), against 23.9 and 22.7 nm from all three axes minus the control and 21.2 nm from the
515 kb pair. A Gaussian vector with the measured axis variances has 2 Var(d) = 0.066 and
0.064 µm², close to the 0.072 and 0.066 µm² measured within tracks: the "extra spread" above
was mostly this anisotropy. The shape fit has an in-plane reading for that reason
(`--shape-groups 1A2_120min,1B1_120min,1F4_120min`).
Clones (Table S1 of the deposit; all carry the RAD21 degron): 1A2 = LacO + TetO, 1B1 = LacO +
TetO + CTCF sites, 1F4 = LacO + TetO-promoter. The sigma columns are fit precisions (18 to
34 nm), far below the localization error of the same-locus control; do not use them as the
error.

**In-plane shape fit (owner's PC, 2026-12-26, code 4f0e060; preliminary).** Time per unit 2.0
to 3.9 ms for assumed in-plane errors of 0 to 4 x (sigma_x^2 + sigma_y^2); interior optima, poor
fits (log RMSE 0.05 to 0.14; simulated slope 0.45 to 0.49 against 0.25 to 0.40 measured). The
30 s and 300 s points agree on one time only if the in-plane error is 0.011 to 0.013 um2,
which gives 5.3 to 6.3 ms and 18.1 to 21.5 nm. So the 150 kb data allow about 2 to 6 ms per
unit: compatible with the working 3.40 ms, not narrower. `error free` lines of the same
script fit the in-plane error together with the time.

**Free-error fit (owner's PC, 2026-12-26, code ee74c4c; preliminary).** Good fits (log RMSE
0.003 to 0.041, slopes matched). In-plane error 0.0100 to 0.0132 um2 (71 to 81 nm per axis).
Time per unit, windows 30-150 / 30-300 / 30-420 s: 1A2 4.64 / 4.93 / 5.35 ms; 1B1 4.72 /
5.72 / 6.18 ms; 1F4 5.02 / 5.32 / 5.52 ms. Bead length 20.5-20.7, 18.1-18.3, 21.5-21.6 nm.
The time grows with the window. Against the 515 kb pair on the same frames (4.41 ms; 4.11
to 4.70 by quarter) the two data sets meet near 4.5 to 5 ms; the working 3.40 ms is below
every 150 kb fit. The working clock is unchanged (owner's decision).
