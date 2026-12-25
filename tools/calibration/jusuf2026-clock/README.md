# Jusuf 2026 1 kb clock scripts (owner's PC runs)

Runner and analysis scripts for fitting this engine's clock for the Jusuf et al. (2026) 1 kb mechanics to the Fbn2 RAD21-2h pair MSD (`references/hansen/curves`). They are kept here for review and reproducibility. They run against a **frozen copy** of `chromatin_studio` (passed as the first argument or `--src`), never the live checkout. Run data stays outside the repository, in the folders set in `local_paths.yaml`. The queue scripts take `CLOCK_DATA` (run-data folder, key `clock_data`), `CLOCK_LOCAL` (local scratch, key `local_scratch`) and the conda env (key `conda_env`) from that file through `python tools/paths.py --sh`.

One-unit preset (2,000 beads, sphere radius 11.675), result in `references/hansen/clock-1kb-jusuf2026/`:
- `make_model.py`: bare `jusuf2026_config(cohesin=False, ep_attraction=False)`, marks removed.
- `run_1kb.py`: native OpenMM CUDA replica with streamed float32 frames (adapted from the 10 kb baseline runner); `--continue-from` for segments.
- `queue_1kb.sh`: pilot, then production, dense frames and dt check.
- `analyze_1kb.py`: stationarity, length from 2<R^2>, `fit_time_mapping`, bootstraps, windows, holdout, R^2(s) scaling, single-bead MSD.
- `dtcheck_1kb.py`: dt 0.002 against dt 0.004.

Source geometry (one 70,000-bead chain = 35 x 2 Mb units in the density-0.3 sphere, R = 38.19, no periodic images):
- `make_model_70k.py`, `speed70k.py`: model and GPU speed check (about 10 s to initialize; about 1,800-2,400 steps/s on an RTX 3090).
- `run_70k.py`: `dtcheck` mode, or `burnprod` mode. In `burnprod`, burn-in is watched live on <R^2(515)> over pairs at least 1,000 beads from the ends, then production frames are written.
- `dtcheck_70k.py`: dt 0.008 against dt 0.004, pass only if every quantity is within 2 SE over 34 chain segments. On 2026-11-30 it failed (largest differences: <R^2(1)> +0.05%, z 5.1; 515-pair MSD at lag 100 -0.7%, z -2.4; all others under 2 SE, and every difference under 2%).
- `analyze_70k.py`: fit each trajectory and the combined set to 20-200 s, holdout over the same window, bootstrap over 2,000-bead chain segments, and an estimator check against `calibration.analyze_trajectory`.
- `sampling_70k.py`: how well the finished trajectories were sampled, from saved frames only (added 2026-12-25 for the research-grade standard, [docs/RESEARCH_GRADE.md](../../../docs/RESEARCH_GRADE.md)). `--traj A,A-cont1,A-cont2 --traj B,B-cont1,B-cont2 --out REPORT.json`: drops repeated frames where segments join, measures the autocorrelation of the 515-bead vector, the drift of <R^2(515)> between halves and of <R^2(s)> on every scale between the first and last tenth (errors over chain segments), and writes the label from `chromatin_studio.sampling.grade`. Not yet run on the real frames.
- `queue_70k.sh`: waits for the 1 kb queue, then dt check, then trajectories with seeds 1 and 2.

Resuming an interrupted production (added 2026-12-06): `run_70k.py --mode prodcont --continue-from SEGMENT` starts from the last whole frame of `SEGMENT/coords.f32` with a new noise seed (seed + 1,000,003 x segment) and writes the frames that follow, up to the original target (burn-in end + `--prod-units`); its manifest lists `previous_segments`. `analyze_70k.py` concatenates the segments; `--allow-partial` accepts an interrupted segment and `--max-frames N` truncates every trajectory to N frames. `queue_70k_b.sh` is the dt 0.004 start (2026-12-01; ended when the desktop app updated), `queue_70k_c.sh` and `queue_70k_d.sh` the continuations (the first ended on a device-wide CUDA_ERROR_ILLEGAL_ADDRESS while another process used the GPU: give long runs the GPU alone).
