"""Fit the 200 bp nucleosome-unit clock to live-cell single-nucleosome MSD.

Length is fixed by geometry (the bead diameter, which in this engine equals the
rest bond length 0.85, is one nucleosome core, ~11 nm). Time is then the only
free parameter: the simulated single-bead MSD is passed through the same camera
model as the experiment (exposure blur and localization noise) and compared
with the measured curve on a log scale.

Usage:
  python references/nucleosome_msd/fit_clock200.py --runs DIR [DIR ...] --output report.json

Reads window.f32 / full.f32 / manifest.json written by run_clock200.py.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

REFERENCE = json.loads((Path(__file__).with_name("reference.json")).read_text())


def load(run):
    m = json.loads((run / "manifest.json").read_text())
    lo, hi = m["window"]
    w = np.fromfile(run / "window.f32", dtype=np.float32).reshape(-1, hi - lo, 3).astype(np.float64)
    n = m["config"]["chromatin"]["beads"]
    full = np.fromfile(run / "full.f32", dtype=np.float32).reshape(-1, n, 3).astype(np.float64)
    return m, w, full


def blurred_msd(window, frame_time, T, lags_s, exposure_s, stride=16):
    """MSD (reduced length^2) of exposure-averaged positions at physical lags."""
    nb = max(1, int(round(exposure_s / T / frame_time)))
    if nb > 1:
        c = np.cumsum(np.concatenate([np.zeros((1,) + window.shape[1:]), window]), axis=0)
        x = (c[nb:] - c[:-nb]) / nb
    else:
        x = window
    out = []
    for lag in lags_s:
        k = int(round(lag / T / frame_time))
        if k < 1 or k > 0.8 * len(x):
            out.append(np.nan)
            continue
        d = x[k::stride] - x[:-k:stride][: len(x[k::stride])]
        out.append(float(np.mean(np.einsum("tbi,tbi->tb", d, d))))
    return np.array(out)


def curve_table(windows, frame_time, grid, lags, exposure):
    """Per-replica blurred MSD (reduced) for every trial clock: [T, replica, lag]."""
    return np.array([[blurred_msd(w, frame_time, T, lags, exposure) for w in windows] for T in grid])


def fit_from_table(table, grid, lags, target, L_um, noise_um2, pick=None):
    per = table if pick is None else table[:, pick]
    mean = per.mean(axis=1) * L_um ** 2 + noise_um2            # [T, lag]
    ok = np.all(np.isfinite(mean), axis=1)
    rmse = np.full(len(grid), np.inf)
    rmse[ok] = np.sqrt(np.mean((np.log(mean[ok]) - np.log(target)) ** 2, axis=1))
    i = int(np.argmin(rmse))
    slope = float(np.polyfit(np.log(lags), np.log(mean[i]), 1)[0])
    return {"time_s_per_unit": float(grid[i]), "log_rmse": float(rmse[i]), "model_slope": slope,
            "at_search_boundary": bool(i in (0, len(grid) - 1) or not ok[max(i - 1, 0)] or not ok[min(i + 1, len(grid) - 1)]),
            "model_um2": mean[i].tolist()}


def statics(fulls, start_frame, L_nm, seps=(5, 10, 25, 50, 100, 250, 500)):
    rows = {}
    for s in seps:
        vals = []
        for f in fulls:
            x = f[start_frame:]
            n = x.shape[1]
            i = np.arange(100, n - 100 - s)
            vals.append(float(np.mean(np.sum((x[:, i + s] - x[:, i]) ** 2, axis=2))))
        rows[str(s)] = {"kb": s * 0.2, "rms_nm": math.sqrt(np.mean(vals)) * L_nm,
                        "replica_rms_nm": [math.sqrt(v) * L_nm for v in vals]}
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--runs", nargs="+", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--discard-frames", type=int, default=0, help="window frames dropped from the start")
    a = p.parse_args()
    ref = REFERENCE
    fit_ref = ref["fit_target"]
    lags = np.arange(1, 11) * fit_ref["frame_interval_s"]
    target = fit_ref["amplitude_um2"] * lags ** fit_ref["exponent"]
    sigma = ref["camera"]["localization_sd_nm"] / 1000
    noise3d = ref["camera"]["dimension_factor_2d_to_3d"] * 4 * sigma ** 2
    exposure = ref["camera"]["exposure_s"]

    runs = [load(r) for r in a.runs]
    manifest = runs[0][0]
    frame_time = manifest["frame_every"] * manifest["dt"]
    windows = [w[a.discard_frames:] for _, w, _ in runs]
    first_full = manifest["recorded_from_full_frame"]
    grid = np.geomspace(2e-6, 2e-4, 81)

    report = {"reference": ref, "runs": [str(r) for r in a.runs], "frame_time_reduced": frame_time,
              "replicas": len(runs), "lags_s": lags.tolist(), "target_um2": target.tolist(),
              "noise_offset_um2": noise3d, "fits": {}}
    table = curve_table(windows, frame_time, grid, lags, exposure)
    table_noblur = curve_table(windows, frame_time, grid, lags, 1e-12)
    rng = np.random.default_rng(1)
    picks = [rng.integers(0, len(windows), len(windows)) for _ in range(500)]
    for name, L_nm in ref["length"]["candidates_nm_per_unit"].items():
        L_um = L_nm / 1000
        primary = fit_from_table(table, grid, lags, target, L_um, noise3d)
        T = primary["time_s_per_unit"]
        boot = [fit_from_table(table, grid, lags, target, L_um, noise3d, pick)["time_s_per_unit"] for pick in picks]
        sens = {
            "no_noise_offset": fit_from_table(table, grid, lags, target, L_um, 0.0),
            "no_blur": fit_from_table(table_noblur, grid, lags, target, L_um, noise3d),
            "noise_offset_x1.5": fit_from_table(table, grid, lags, target, L_um, 1.5 * noise3d),
        }
        held = {}
        for hname, h in ref["holdouts"].items():
            hl = np.array([l for l in lags if h["lags_s"][0] <= l <= h["lags_s"][1]])
            obs = h["amplitude_um2"] * hl ** h["exponent"] if "amplitude_um2" in h else None
            mean = np.array([blurred_msd(w, frame_time, T, hl, exposure) for w in windows]).mean(axis=0) * L_um ** 2 + noise3d
            row = {"model_slope": float(np.polyfit(np.log(hl), np.log(mean), 1)[0]), "observed_exponent": h["exponent"]}
            if obs is not None:
                row["log_rmse"] = float(np.sqrt(np.mean((np.log(mean) - np.log(obs)) ** 2)))
                row["model_over_observed_median"] = float(np.median(mean / obs))
            held[hname] = row
        # Single-bead MSD plateau over the longest lags available (constraint radius check).
        longest = []
        for w in windows:
            k = len(w) // 3
            d = w[k:] - w[:-k]
            longest.append(float(np.mean(np.einsum("tbi,tbi->tb", d, d))))
        plateau_um2 = float(np.mean(longest)) * L_um ** 2
        report["fits"][name] = {
            "length_nm_per_unit": L_nm, "primary": primary,
            "bootstrap_time_s_per_unit_95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "sensitivity": {k: {kk: v[kk] for kk in ("time_s_per_unit", "log_rmse", "model_slope", "at_search_boundary")}
                            for k, v in sens.items()},
            "holdouts": held,
            "longest_lag": {"lag_s": len(windows[0]) // 3 * frame_time * T, "msd_um2": plateau_um2,
                            "rc_equivalent_nm": math.sqrt(plateau_um2 / 1.2) * 1000,
                            "note": "Rc = sqrt(MSD/1.2) assumes the lag has reached the plateau; a lower bound otherwise."},
            "statics": statics([f for _, _, f in runs], first_full, L_nm),
        }
    c = manifest["config"]
    n, R = c["chromatin"]["beads"], c["simulation"]["confinement_radius"]
    L = ref["length"]["candidates_nm_per_unit"]["nucleosome_core"]
    report["density_mM"] = n / (4 / 3 * math.pi * (R * L * 1e-8) ** 3) / 6.022e23 * 1e3
    a.output.write_text(json.dumps(report, indent=1))
    for name, f in report["fits"].items():
        print(name, f["length_nm_per_unit"], "nm/unit ->", f"{f['primary']['time_s_per_unit']:.3g} s/unit",
              f["bootstrap_time_s_per_unit_95"], "rmse", round(f["primary"]["log_rmse"], 3),
              "slope", round(f["primary"]["model_slope"], 3))


if __name__ == "__main__":
    main()
