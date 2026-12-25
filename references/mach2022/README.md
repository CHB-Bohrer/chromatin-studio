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

**The fit (added 2026-12-25, not yet run on real frames).**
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
