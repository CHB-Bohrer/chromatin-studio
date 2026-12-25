"""Fit the 70k source-geometry chain to Fbn2 RAD21-2h (515 kb pair), 20-200 s.

Usage: analyze_70k.py SRC MODEL OUT TRAJ_DIR [TRAJ_DIR ...] [--window 20,200]

Per trajectory, and combined:
  observable: relative-pair MSD of R = r[i+515] - r[i], averaged over every start bead i
              with both beads >= 1,000 beads from the chain ends (same estimator as
              calibration.analyze_trajectory, relative_pair; checked on one pair);
  length:     1000*sqrt(E|R|^2_exp,noise-corrected / <R^2>_sim)   (matching 2<R^2>);
  time:       calibration.fit_time_mapping, length fixed, window 20-200 s;
  holdout:    fixed mapping applied to the holdout curve over the same window, no refit;
  errors:     bootstrap over chain segments of 2,000 start beads (pairs within a segment
              are correlated; segments much less so, as 2,000 > 515).
"""
import argparse, json, math, os, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("src"); ap.add_argument("model"); ap.add_argument("out"); ap.add_argument("traj", nargs="+")
ap.add_argument("--window", default="20,200")
ap.add_argument("--max-frames", type=int, default=0, help="use only the first N frames of each trajectory (0 = all)")
ap.add_argument("--frames", default=None, help="START:STOP, use only these frames of each trajectory (for example 0:625 for the first "
                                               "quarter of 2,501); shows how far a drift during the run moves the fitted clock")
ap.add_argument("--allow-partial", action="store_true", help="accept an interrupted segment (status running/failed): its whole frames are used")
ap.add_argument("--bootstrap", type=int, default=400)
ap.add_argument("--lags", type=int, default=90)
ap.add_argument("--edge", type=int, default=1000)
ap.add_argument("--seg", type=int, default=2000)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
sys.path.insert(0, a.src)
from chromatin_studio.calibration import analyze_trajectory, fit_time_mapping, config_fingerprint

REF = os.path.join(a.src, "references", "hansen", "curves")
exp_fit = json.load(open(os.path.join(REF, "fbn2-rad21-2h-fit-corrected.json")))
exp_hold = json.load(open(os.path.join(REF, "fbn2-rad21-2h-holdout-corrected.json")))


def moment(curve):
    def find(o):
        if isinstance(o, dict):
            if "noise_corrected_mean_squared_distance_um2" in o:
                return o["noise_corrected_mean_squared_distance_um2"]
            for v in o.values():
                r = find(v)
                if r is not None:
                    return r
        return None
    return find(curve["analysis"])


M_FIT, M_HOLD = moment(exp_fit), moment(exp_hold)
WINDOW = tuple(float(x) for x in a.window.split(","))
SEP, EDGE, SEG = 515, a.edge, a.seg
MODEL = json.load(open(a.model))
L = lambda r2: 1000 * math.sqrt(M_FIT / r2)


def per_segment(d):
    m = json.load(open(os.path.join(d, "manifest.json")))
    assert m["status"] == "complete" or a.allow_partial, d
    n, fi = m["beads"], m["frame_interval_reduced"]
    # A continued trajectory: earlier segments first (their whole frames), then this one.
    parts = []
    for seg_dir in m.get("previous_segments", []) + [d]:
        f = os.path.join(seg_dir, "coords.f32")
        whole = os.path.getsize(f) // (n * 3 * 4)
        parts.append(np.memmap(f, dtype=np.float32, mode="r", shape=(whole, n, 3)))
    bounds = np.cumsum([0] + [len(x) for x in parts])

    class Frames:
        def __len__(self):
            return int(bounds[-1])

        def __getitem__(self, sl):
            lo, hi = sl.start, min(sl.stop, int(bounds[-1]))
            out = []
            for j, x in enumerate(parts):
                a0, a1 = max(lo, bounds[j]), min(hi, bounds[j + 1])
                if a1 > a0:
                    out.append(x[a0 - bounds[j]:a1 - bounds[j]])
            return np.concatenate(out)
    X = Frames()
    first, last = 0, len(X)
    if a.frames:
        lo, _, hi = a.frames.partition(":")
        first, last = int(lo or 0), min(int(hi or len(X)), len(X))
        assert 0 <= first < last, "--frames START:STOP needs 0 <= START < STOP"
    if a.max_frames:
        last = min(last, first + a.max_frames)
    F = last - first
    starts = np.arange(EDGE, n - EDGE - SEP)
    R = np.empty((F, len(starts), 3), dtype=np.float32)
    for s in range(0, F, 200):
        B = np.asarray(X[first + s:first + min(s + 200, F)])
        R[s:s + 200] = B[:, starts + SEP] - B[:, starts]
    segs = [(k, min(k + SEG, len(starts))) for k in range(0, len(starts), SEG)]
    segs = [s for s in segs if s[1] - s[0] >= SEG // 2]
    offsets = np.unique(np.rint(np.geomspace(1, F // 2, a.lags)).astype(int))
    msd = np.zeros((len(segs), len(offsets))); r2 = np.zeros(len(segs))
    for j, (lo, hi) in enumerate(segs):
        Rs = R[:, lo:hi].astype(np.float64)
        r2[j] = np.mean(np.sum(Rs * Rs, axis=2))
        for k, o in enumerate(offsets):
            D = Rs[o:] - Rs[:-o]
            msd[j, k] = np.mean(np.sum(D * D, axis=2))
    # estimator check against calibration.analyze_trajectory on the first pair
    i0 = int(starts[0]); t = np.arange(F) * fi
    pos = np.stack([R[:, 0].astype(float), np.zeros((F, 3))], axis=1)
    ref = analyze_trajectory({"time": t.tolist(), "positions": pos.tolist(), "beads": [0, 1], "dimension": 3,
                              "observable": "relative_pair", "drift_correction": "none",
                              "source": f"pair {i0}-{i0 + SEP}", "max_lag_steps": F // 2})
    D0 = R[:, :1].astype(float)
    mine = [float(np.mean(np.sum((D0[o:] - D0[:-o]) ** 2, axis=2))) for o in offsets]
    ref_at = np.interp(offsets * fi, ref["lag"], ref["msd"])
    check = float(np.max(np.abs(np.array(mine) / ref_at - 1)))
    del R
    return {"name": os.path.basename(d.rstrip("/\\")), "seed": m["seed"], "dt": m["dt"], "lag": (offsets * fi).tolist(),
            "seg_msd": msd, "seg_r2": r2, "burn_in": m.get("burn_in"), "frames": F, "first_frame": first, "frame_interval": fi,
            "estimator_check_max_rel_diff": check, "pairs": int(len(starts)), "segments": len(segs), "trajectory_segments": len(parts), "status": m["status"]}


def curve(lag, msd, label):
    return {"lag": list(map(float, lag)), "msd": list(map(float, msd)), "dimension": 3, "observable": "relative_pair",
            "drift_correction": "none", "lag_unit": "reduced_time", "msd_unit": "reduced_length_squared",
            "source": label, "baseline_fingerprint": config_fingerprint(MODEL)}


def fit(sim, length):
    return fit_time_mapping({"simulation": sim, "experiment": exp_fit, "length_nm": length,
                             "length_source": "matching 2<R^2> at 515 beads over all interior pairs vs noise-corrected fit-subset moment",
                             "fit_min_s": WINDOW[0], "fit_max_s": WINDOW[1], "source_kind": "experimental",
                             "notes": "70,000-bead jusuf2026 bare chain in the source sphere (density 0.3); native OpenMM CUDA."}, MODEL)


def evaluate(sim, length_nm, time_s, exp):
    lag = np.asarray(exp["lag"], float); msd = np.asarray(exp["msd"], float)
    m = (lag >= WINDOW[0]) & (lag <= WINDOW[1])
    xs = np.log(sim["lag"]); ys = np.log(sim["msd"]) + 2 * math.log(length_nm / 1000)
    xe, ye = np.log(lag[m]), np.log(msd[m])
    pred = np.interp(xe - math.log(time_s), xs, ys)
    return {"log_rmse": float(np.sqrt(np.mean((pred - ye) ** 2))), "simulation_slope": float(np.polyfit(xe, pred, 1)[0]),
            "experimental_slope": float(np.polyfit(xe, ye, 1)[0]), "mean_log_bias": float(np.mean(pred - ye))}


def analyse(label, lag, seg_msd, seg_r2, rng):
    r2 = float(seg_r2.mean()); length = L(r2)
    sim = curve(lag, seg_msd.mean(0), label)
    f = fit(sim, length); p = f["profile"]
    boot = []
    for _ in range(a.bootstrap):
        i = rng.integers(0, len(seg_r2), len(seg_r2))
        lb = L(seg_r2[i].mean())
        try:
            boot.append((lb, fit(curve(lag, seg_msd[i].mean(0), "b"), lb)["profile"]["time_s"]))
        except ValueError:
            pass
    boot = np.array(boot)
    q = lambda v: [float(np.percentile(v, x)) for x in (2.5, 50, 97.5)]
    hold = evaluate(sim, length, p["time_s"], exp_hold)
    return {"R2_515": r2, "two_R2_515": 2 * r2, "length_nm": length, "time_s_per_unit": p["time_s"],
            "status": p["status"], "fit_diagnostics": f["diagnostics"],
            "bootstrap_segments": {"n": len(boot), "segments": len(seg_r2), "length_nm": q(boot[:, 0]), "time_s": q(boot[:, 1])} if len(boot) else None,
            "holdout_same_window": dict(hold, predicted_moment_um2=r2 * (length / 1000) ** 2, observed_moment_um2=M_HOLD),
            "comparison": f["comparison"], "simulation_curve": sim, "profile": p}


rng = np.random.default_rng(11)
runs = [per_segment(d) for d in a.traj]
n = min(len(r["lag"]) for r in runs)
assert all(np.allclose(r["lag"][:n], runs[0]["lag"][:n]) for r in runs), "trajectories need equal frame spacing"
report = {"window_s": WINDOW, "frames_option": a.frames, "experimental_moments_um2": {"fit": M_FIT, "holdout": M_HOLD},
          "source_calibration": {"length_nm": 21.0, "time_per_polychrom_step_us": 48.0, "R2_515_implied_by_21nm": M_FIT / 0.021 ** 2},
          "trajectories": {}}
for r in runs:
    res = analyse(r["name"], r["lag"][:n], r["seg_msd"][:, :n], r["seg_r2"], rng)
    res.update(seed=r["seed"], dt=r["dt"], burn_in=r["burn_in"], frames=r["frames"], pairs=r["pairs"],
               first_frame=r["first_frame"], segments=r["segments"], estimator_check_max_rel_diff=r["estimator_check_max_rel_diff"],
               time_s_per_step=res["time_s_per_unit"] * r["dt"])
    report["trajectories"][r["name"]] = res
if len(runs) > 1:
    res = analyse("combined", runs[0]["lag"][:n], np.concatenate([r["seg_msd"][:, :n] for r in runs]),
                  np.concatenate([r["seg_r2"] for r in runs]), rng)
    res["time_s_per_step"] = res["time_s_per_unit"] * runs[0]["dt"]
    report["combined"] = res
json.dump(report, open(os.path.join(a.out, "clock-70k-report.json"), "w"), indent=1, default=float)
for k, r in list(report["trajectories"].items()) + ([("combined", report["combined"])] if "combined" in report else []):
    d = r["fit_diagnostics"]; h = r["holdout_same_window"]; b = r["bootstrap_segments"]
    print(f"{k}: <R2(515)>={r['R2_515']:.1f} length={r['length_nm']:.2f} nm  time={r['time_s_per_unit']:.4g} s/unit "
          f"({r['time_s_per_step']*1e6:.2f} us/step) status={r['status']}")
    print(f"   fit logRMSE={d['log_rmse']:.3f} slope sim/exp={d['simulation_slope']:.3f}/{d['experimental_slope']:.3f} boundary={d['boundary_optimum']}")
    print(f"   holdout logRMSE={h['log_rmse']:.3f} bias={h['mean_log_bias']:+.3f} slope sim/exp={h['simulation_slope']:.3f}/{h['experimental_slope']:.3f}")
    if b: print(f"   bootstrap (segments) 95%: length {b['length_nm']}  time {b['time_s']}")
    if "estimator_check_max_rel_diff" in r: print(f"   estimator check vs analyze_trajectory: {r['estimator_check_max_rel_diff']:.2e}; burn-in {r['burn_in']}")
