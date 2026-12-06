"""1 kb jusuf2026 bare-polymer clock: fit length and time to Fbn2 RAD21-2h (515 kb pair).

Usage: analyze_1kb.py SRC RUNS_DIR PREFIX OUT [--burn B] [--frames-every K]

Same method as tools/analyze_fbn2.py (10 kb baseline):
 1. stationarity of <R^2> (515-bead separation) in windows, pooled over replicas;
 2. length: length_nm = 1000*sqrt(E|R|^2_exp,noise-corrected / E|R|^2_sim)
    (matching 2<R^2>); E|R|^2_sim from the primary pair 742-1257 and, as the
    main estimator, the mean over all interior 515-apart pairs;
 3. time: chromatin_studio.calibration.fit_time_mapping on the replica-mean
    relative-pair MSD (analyze_trajectory, observable relative_pair), length fixed;
 4. replica bootstrap (and half-trajectory block bootstrap) for uncertainty;
 5. held-out acquisition curve, no refitting;
 6. implied single-bead (locus) MSD at 0.05-0.5 s for comparison with Shinkai 2016.
"""
import argparse, glob, json, math, os, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("src"); ap.add_argument("runs"); ap.add_argument("prefix"); ap.add_argument("out")
ap.add_argument("--burn", type=float, default=None, help="reduced time discarded (default: 1/4 of shortest replica)")
ap.add_argument("--window", default="20,1200")
ap.add_argument("--max-lag-frac", type=float, default=0.5)
ap.add_argument("--bootstrap", type=int, default=400)
ap.add_argument("--dense", default=None, help="glob (relative to RUNS) of dense-frame segments for single-bead MSD")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
sys.path.insert(0, a.src)
from chromatin_studio.calibration import analyze_trajectory, fit_time_mapping, config_fingerprint

REF = os.path.join(a.src, "references", "hansen", "curves")
exp_fit = json.load(open(os.path.join(REF, "fbn2-rad21-2h-fit-corrected.json")))
exp_hold = json.load(open(os.path.join(REF, "fbn2-rad21-2h-holdout-corrected.json")))
M_FIT = exp_fit["analysis"]["noise_corrected_mean_squared_distance_um2"] if "noise_corrected_mean_squared_distance_um2" in exp_fit["analysis"] else None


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
SEP = 515
PRIMARY = (742, 1257)
POOL = [(i, i + SEP) for i in range(600, 900, 25)]        # 12 interior pairs centred on the chain
LOCUS = list(range(900, 1100, 10))                          # 20 central beads for single-bead MSD
TRACK = sorted({b for p in [PRIMARY] + POOL for b in p} | set(LOCUS))
IDX = {b: k for k, b in enumerate(TRACK)}
WINDOW = tuple(float(x) for x in a.window.split(","))
CHUNK = 2000
RS_SEPS = [1, 2, 5, 10, 20, 30, 50, 75, 100, 150, 200, 300, 515]   # R^2(s) on every 10th frame


def load():
    reps = []
    for base in sorted(d for d in glob.glob(os.path.join(a.runs, a.prefix + "-r*")) if "-ext" not in d):
        segs = [base] + sorted(glob.glob(base + "-ext*"), key=lambda s: int(s.rsplit("-ext", 1)[1]))
        Ps, ts, r2all, rs, trs, meta = [], [], [], [], [], None
        for k, d in enumerate(segs):
            m = json.load(open(os.path.join(d, "manifest.json")))
            n = m["beads"]
            X = np.memmap(os.path.join(d, "coords.f32"), dtype=np.float32, mode="r")
            nf = X.size // (n * 3)
            if m["status"] != "complete":          # allow analysis of a running segment's written frames
                nf -= 1
            X = X[: nf * n * 3].reshape(nf, n, 3)
            meta = meta or m
            t = m.get("start_time", 0.0) + np.arange(nf) * m["frame_interval_reduced"]
            first = 1 if k else 0
            keep = np.arange(first, nf)
            Ps.append(np.asarray(X[keep][:, TRACK], dtype=float)); ts.append(t[keep])
            for s in range(0, len(keep), CHUNK):
                B = np.asarray(X[keep[s:s + CHUNK]], dtype=float)
                D = B[:, 100 + SEP:-100] - B[:, 100:-100 - SEP]
                r2all.append(np.mean(np.sum(D * D, axis=2), axis=1))
                rs.append(np.array([[np.mean(np.sum((F[100 + q:-100] - F[100:-100 - q]) ** 2, axis=1)) for q in RS_SEPS]
                                    for F in B[::10]]))
                trs.append(t[keep[s:s + CHUNK]][::10])
            if m["status"] != "complete":
                break
        t = np.concatenate(ts)
        reps.append({"name": os.path.basename(base), "seed": meta["seed"], "dt": meta["dt"], "t": t,
                     "P": np.concatenate(Ps), "r2_interior": np.concatenate(r2all),
                     "rs": np.concatenate(rs), "t_rs": np.concatenate(trs),
                     "fingerprint": meta["baseline_fingerprint"], "segments": len(Ps)})
    return reps


def pair_R(rep, p):
    return rep["P"][:, IDX[p[0]]] - rep["P"][:, IDX[p[1]]]


def curve_for(t, R, label):
    pos = np.stack([R, np.zeros_like(R)], axis=1)
    max_lag = max(4, int(len(t) * a.max_lag_frac) if a.max_lag_frac < 0.5 else len(t) // 2)
    return analyze_trajectory({"time": t.tolist(), "positions": pos.tolist(), "beads": [0, 1], "dimension": 3,
                               "observable": "relative_pair", "drift_correction": "none", "source": label,
                               "config": MODEL, "max_lag_steps": max_lag})


def rep_curve(rep, pairs, burn, t_range=None):
    keep = rep["t"] >= burn
    if t_range is not None:
        keep &= (rep["t"] >= t_range[0]) & (rep["t"] < t_range[1])
    t = rep["t"][keep]
    cs = [curve_for(t, pair_R(rep, p)[keep], f"{rep['name']} pair {p[0]}-{p[1]}") for p in pairs]
    c = dict(cs[0]); c["msd"] = np.mean([x["msd"] for x in cs], axis=0).tolist()
    return c


def mean_curve(curves, label):
    n = min(len(c["lag"]) for c in curves)
    sim = {k: curves[0][k] for k in ("dimension", "observable", "drift_correction", "lag_unit", "msd_unit")}
    sim["lag"] = curves[0]["lag"][:n]
    sim["msd"] = np.mean([c["msd"][:n] for c in curves], axis=0).tolist()
    sim["source"] = label; sim["baseline_fingerprint"] = FP
    return sim


def fit(sim, length_nm, window=WINDOW, exp=exp_fit):
    return fit_time_mapping({"simulation": sim, "experiment": exp, "length_nm": length_nm,
                             "length_source": "matching 2<R^2> at 515 beads: interior-pair mean vs noise-corrected fit-subset moment",
                             "fit_min_s": window[0], "fit_max_s": window[1], "source_kind": "experimental",
                             "notes": "jusuf2026_1kb bare polymer (no extrusion, no E-P); native OpenMM CUDA; Fbn2 RAD21 2h 515 kb pair."}, MODEL)


def evaluate(sim, length_nm, time_s, exp, window):
    lag = np.asarray(exp["lag"], float); msd = np.asarray(exp["msd"], float)
    m = (lag >= window[0]) & (lag <= window[1])
    xs = np.log(sim["lag"]); ys = np.log(sim["msd"]) + 2 * math.log(length_nm / 1000)
    xe, ye = np.log(lag[m]), np.log(msd[m])
    pred = np.interp(xe - math.log(time_s), xs, ys)
    return {"log_rmse": float(np.sqrt(np.mean((pred - ye) ** 2))), "simulation_slope": float(np.polyfit(xe, pred, 1)[0]),
            "experimental_slope": float(np.polyfit(xe, ye, 1)[0]), "mean_log_bias": float(np.mean(pred - ye))}


def locus_msd(reps, burn, time_s, length_nm):
    """Single-bead MSD (3D, no drift correction) of 20 central beads, mapped with the fitted clock."""
    curves = []
    for r in reps:
        keep = r["t"] >= burn
        t = r["t"][keep]; P = r["P"][keep][:, [IDX[b] for b in LOCUS]]
        curves.append(analyze_trajectory({"time": t.tolist(), "positions": P.tolist(), "beads": list(range(len(LOCUS))),
                                          "dimension": 3, "observable": "locus", "drift_correction": "none",
                                          "source": r["name"] + " locus", "max_lag_steps": min(len(t) // 2, 200)}))
    n = min(len(c["lag"]) for c in curves)
    lag = np.array(curves[0]["lag"][:n]) * time_s
    msd = np.mean([c["msd"][:n] for c in curves], axis=0) * (length_nm / 1000) ** 2
    out = {"lag_s": lag.tolist(), "msd_um2_3d": msd.tolist(), "frame_interval_s": float(lag[0])}
    sel = (lag >= 0.05) & (lag <= 0.5)
    if sel.sum() >= 2:
        sl, ic = np.polyfit(np.log(lag[sel]), np.log(msd[sel]), 1)
        out.update(fit_0p05_0p5s={"amplitude_um2": float(math.exp(ic)), "exponent": float(sl), "points": int(sel.sum())},
                   shinkai2016={"amplitude_um2": 0.018, "exponent": 0.44},
                   ratio_to_shinkai={str(x): math.exp(np.interp(math.log(x), np.log(lag), np.log(msd))) / (0.018 * x ** 0.44)
                                     for x in (0.05, 0.1, 0.2, 0.5)})
    else:
        out["note"] = f"frame interval {lag[0]:.3g} s; too few lags within 0.05-0.5 s"
        if lag[0] > 0.05:
            x = float(lag[0]); y = float(msd[0])
            out["first_lag"] = {"lag_s": x, "msd_um2": y, "shinkai_at_same_lag": 0.018 * x ** 0.44}
    return out


reps = load()
assert reps, "no replicas"
MODEL = json.load(open(os.path.join(a.runs, "model-1kb-bare.json")))
FP = config_fingerprint(MODEL)
assert all(r["fingerprint"] == FP for r in reps), "fingerprint mismatch"
T = min(r["t"][-1] for r in reps)
reps = [dict(r, P=r["P"][r["t"] <= T], r2_interior=r["r2_interior"][r["t"] <= T], t=r["t"][r["t"] <= T]) for r in reps]
burn = a.burn if a.burn is not None else T / 4

# 1. stationarity
edges = np.linspace(0, T, 9)
stat = {"window_edges_reduced": edges.tolist()}
for name, f in {"r2_742_1257": lambda r: np.sum(pair_R(r, PRIMARY) ** 2, axis=1),
                "r2_pool12": lambda r: np.mean([np.sum(pair_R(r, p) ** 2, axis=1) for p in POOL], axis=0),
                "r2_interior_all": lambda r: r["r2_interior"]}.items():
    per = np.array([[f(r)[(r["t"] >= lo) & (r["t"] < hi + 1e-9)].mean() for lo, hi in zip(edges[:-1], edges[1:])] for r in reps])
    diffs = []
    for r in reps:
        v, t = f(r), r["t"]; mid = burn + (T - burn) / 2
        diffs.append(v[(t >= mid)].mean() - v[(t >= burn) & (t < mid)].mean())
    diffs = np.array(diffs)
    stat[name] = {"window_mean": per.mean(0).tolist(), "window_se": (per.std(0, ddof=1) / math.sqrt(len(reps))).tolist(),
                  "post_burn_drift": float(diffs.mean()),
                  "post_burn_drift_z": float(diffs.mean() / (diffs.std(ddof=1) / math.sqrt(len(diffs)) + 1e-30))}

# 2. length
r2_interior = np.array([r["r2_interior"][r["t"] >= burn].mean() for r in reps])
r2_primary = np.array([np.sum(pair_R(r, PRIMARY)[r["t"] >= burn] ** 2, axis=1).mean() for r in reps])
r2_pool = np.array([np.mean([np.sum(pair_R(r, p)[r["t"] >= burn] ** 2, axis=1).mean() for p in POOL]) for r in reps])
L = lambda r2: 1000 * math.sqrt(M_FIT / r2)
length = L(r2_interior.mean())
# R^2(s) scaling; confinement-free extrapolation to 515 beads as an ideal (melt-like) chain from s = 20-50
rs = np.mean([r["rs"][(r["t_rs"] >= burn) & (r["t_rs"] <= T)].mean(axis=0) for r in reps], axis=0)
rs_tab = {str(q): float(v) for q, v in zip(RS_SEPS, rs)}
per_bead = {str(q): float(rs[i] / q) for i, q in enumerate(RS_SEPS)}
c_inf = float(np.mean([rs[RS_SEPS.index(q)] / q for q in (20, 30, 50)]))
r2_515_ideal = 515 * c_inf
rs_block = {"R2_by_separation": rs_tab, "R2_over_s": per_bead, "C_s20_50": c_inf,
            "R2_515_ideal_extrapolation": r2_515_ideal, "length_nm_if_unconfined_ideal": L(r2_515_ideal),
            "uniform_sphere_R2": 1.2 * MODEL["simulation"]["confinement_radius"] ** 2,
            "length_nm_jusuf_source": 21.0, "R2_515_implied_by_21nm": M_FIT / 0.021 ** 2}

# 3. time
cur_pool = [rep_curve(r, POOL, burn) for r in reps]
cur_prim = [rep_curve(r, [PRIMARY], burn) for r in reps]
sim_pool = mean_curve(cur_pool, f"{len(reps)}-replica mean, 12 pairs 515 apart (600-875 to 1115-1390), t>={burn:g}")
sim_prim = mean_curve(cur_prim, f"{len(reps)}-replica mean, pair 742-1257, t>={burn:g}")
f_pool = fit(sim_pool, length)
f_prim = fit(sim_prim, L(r2_primary.mean()))
p = f_pool["profile"]; time_s = p["time_s"]

# 4. uncertainty
rng = np.random.default_rng(7)
boot = []
for _ in range(a.bootstrap):
    idx = rng.integers(0, len(reps), len(reps))
    lb = L(r2_interior[idx].mean())
    try:
        boot.append((lb, fit(mean_curve([cur_pool[i] for i in idx], "b"), lb)["profile"]["time_s"]))
    except ValueError:
        pass
boot = np.array(boot)
q = lambda v: [float(np.percentile(v, x)) for x in (2.5, 50, 97.5)]
# half-trajectory blocks: 2 per replica (8 blocks for 4 replicas)
mid = burn + (T - burn) / 2
blocks, block_r2 = [], []
for r in reps:
    for lo, hi in ((burn, mid), (mid, T + 1)):
        sel = (r["t"] >= lo) & (r["t"] < hi)
        blocks.append(rep_curve(r, POOL, 0, (lo, hi))); block_r2.append(r["r2_interior"][sel].mean())
block_r2 = np.array(block_r2)
bb = []
for _ in range(a.bootstrap):
    idx = rng.integers(0, len(blocks), len(blocks))
    lb = L(block_r2[idx].mean())
    try:
        bb.append((lb, fit(mean_curve([blocks[i] for i in idx], "b"), lb)["profile"]["time_s"]))
    except ValueError:
        pass
bb = np.array(bb)

# windows sensitivity
windows = {}
for w in [(20, 600), (20, 1200), (60, 1200), (20, 2400), (20, 3600)]:
    try:
        g = fit(sim_pool, length, w)
        windows[f"{w[0]:g}-{w[1]:g}s"] = {"time_s": g["profile"]["time_s"], "status": g["profile"]["status"],
                                          "log_rmse": g["diagnostics"]["log_rmse"], "boundary": g["diagnostics"]["boundary_optimum"],
                                          "sim_slope": g["diagnostics"]["simulation_slope"], "exp_slope": g["diagnostics"]["experimental_slope"]}
    except ValueError as exc:
        windows[f"{w[0]:g}-{w[1]:g}s"] = {"error": str(exc)}

# 5. holdout
hold = evaluate(sim_pool, length, time_s, exp_hold, WINDOW)
hold_moment = r2_interior.mean() * (length / 1000) ** 2

# 6. single-bead MSD (dense segments if given: short frame interval after equilibration)
if a.dense:
    dense = []
    for d in sorted(glob.glob(os.path.join(a.runs, a.dense))):
        m = json.load(open(os.path.join(d, "manifest.json")))
        if m["status"] != "complete": continue
        X = np.memmap(os.path.join(d, "coords.f32"), dtype=np.float32, mode="r").reshape(-1, m["beads"], 3)
        dense.append({"name": os.path.basename(d), "t": m["start_time"] + np.arange(len(X)) * m["frame_interval_reduced"],
                      "P": np.asarray(X[:, TRACK], dtype=float)})
    loc = locus_msd(dense, 0.0, time_s, length); loc["segments"] = [d["name"] for d in dense]
else:
    loc = locus_msd(reps, burn, time_s, length)

# reduced-unit MSD slope of the sim curve over the mapped window
lag_r = np.array(sim_pool["lag"]); msd_r = np.array(sim_pool["msd"])
sel = (lag_r * time_s >= WINDOW[0]) & (lag_r * time_s <= WINDOW[1])
report = {"model_fingerprint": FP, "replicas": [r["name"] for r in reps], "seeds": [r["seed"] for r in reps],
          "dt": reps[0]["dt"], "reduced_time_per_replica": T, "burn_in_reduced": burn,
          "frame_interval_reduced": float(reps[0]["t"][1] - reps[0]["t"][0]),
          "experimental_moments_um2": {"fit_noise_corrected": M_FIT, "holdout_noise_corrected": M_HOLD},
          "stationarity": stat,
          "E_R2_sim": {"interior_all_pairs": r2_interior.tolist(), "pool12": r2_pool.tolist(), "primary_742_1257": r2_primary.tolist(),
                       "two_R2_interior_mean": 2 * float(r2_interior.mean())},
          "R2_scaling": rs_block,
          "length_nm": {"interior_all_pairs": length, "pool12": L(r2_pool.mean()), "primary_742_1257": L(r2_primary.mean())},
          "time_s_per_unit": time_s, "status": p["status"], "fit_window_s": WINDOW,
          "fit_diagnostics": f_pool["diagnostics"],
          "primary_pair_fit": {"length_nm": L(r2_primary.mean()), "time_s": f_prim["profile"]["time_s"],
                               "status": f_prim["profile"]["status"], "log_rmse": f_prim["diagnostics"]["log_rmse"]},
          "msd_slope_reduced_in_window": float(np.polyfit(np.log(lag_r[sel]), np.log(msd_r[sel]), 1)[0]) if sel.sum() > 2 else None,
          "bootstrap_replicas": {"n": len(boot), "length_nm": q(boot[:, 0]), "time_s": q(boot[:, 1])} if len(boot) else None,
          "bootstrap_half_blocks": {"n": len(bb), "blocks": len(blocks), "length_nm": q(bb[:, 0]), "time_s": q(bb[:, 1])} if len(bb) else None,
          "windows": windows,
          "holdout": dict(hold, predicted_moment_um2=hold_moment, observed_moment_um2=M_HOLD,
                          moment_relative_difference=hold_moment / M_HOLD - 1),
          "single_bead_msd": loc}
json.dump(report, open(os.path.join(a.out, "clock-report.json"), "w"), indent=1, default=float)
json.dump({"simulation_pool": sim_pool, "simulation_primary": sim_prim, "fit_comparison": f_pool["comparison"],
           "profile": p}, open(os.path.join(a.out, "curves.json"), "w"), default=float)
print(json.dumps({k: report[k] for k in ("reduced_time_per_replica", "burn_in_reduced", "E_R2_sim", "length_nm", "time_s_per_unit", "status",
                                         "msd_slope_reduced_in_window", "bootstrap_replicas", "bootstrap_half_blocks", "windows",
                                         "holdout", "primary_pair_fit")}, indent=1, default=float))
d = report["fit_diagnostics"]
print("fit logRMSE", d["log_rmse"], "slopes sim/exp", d["simulation_slope"], d["experimental_slope"], "boundary", d["boundary_optimum"])
print("stationarity", json.dumps(stat, default=float))
print("R2 scaling", json.dumps(rs_block, default=float))
print("single bead", json.dumps({k: v for k, v in loc.items() if k not in ("lag_s", "msd_um2_3d")}, default=float))
