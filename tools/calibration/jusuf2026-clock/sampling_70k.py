"""How well were the 70,000-bead clock runs sampled? Reads saved frames only; runs no simulation.

    python tools/calibration/jusuf2026-clock/sampling_70k.py \
        --traj SEED1,SEED1-cont1,SEED1-cont2 --traj SEED2,SEED2-cont1,SEED2-cont2 --out REPORT.json

Each --traj is one trajectory: its segment folders in the order they were run, separated by commas.
Every folder holds manifest.json and coords.f32 (float32, frames x beads x 3). Folder locations come
from the machine's local_paths.yaml (run data stays outside the repository).

What it answers, for the research-grade standard (docs/RESEARCH_GRADE.md):

 1. Joins. Is the first frame of a continued segment a repeat of the last frame of the one before?
    Repeats are dropped before anything else is computed, and counted in the report.
 2. Relaxation. Autocorrelation of the vector between loci 515 beads apart, over all frames
    (chromatin_studio.sampling.vector_relaxation). It reports how far the vector decorrelated within
    the run, the 1/e time if it was reached, and whether the run is 10 times longer than that.
 3. Drift. Mean-square distance at 515 beads in the second half of the run against the first half,
    as a paired difference over chain segments of 2,000 start beads, and the same by quarters.
 4. All scales (Auhl et al. 2003). Mean-square distance at separations from 1 to 2,000 beads in the
    first tenth of the frames against the last tenth, again over chain segments.
 5. The label from chromatin_studio.sampling.grade with these facts.
 6. Two kinds of starting state, when the trajectories have them: the time average at the probe
    separation, family against family, over chain segments.
 7. Every scale, whole run: mean-square distance at each separation over the analysed frames with
    its standard error over chain segments, all trajectories and each kind of start.
 8. With --windows UNITS: the mean-square distance of each trajectory in consecutive windows of that
    much time since the start of its run (its unsaved burn-in counted), at the probe separation and
    at --window-separations. A walk run and a compact run can then be read side by side while they
    are still running: whether they approach one value, and from which side.

 9. With --inner-fraction F: all of the above for pairs away from the sphere's wall only. A pair counts in
    a frame while the bead midway along the chain between its two beads lies in the inner fraction F of
    the sphere's volume (0.2: the inner fifth, the definition of wall_profile.py and docs/SOX2_LOCUS.md).
    Averages over time are then averages over the counted pair-frames, the vector's autocorrelation counts
    a product once for each of its two end frames at which the pair is inside, and a chain segment that has
    no counted pair in a stretch of time is left out of that comparison (the report says how often).
    Without the option every pair counts and the numbers are the old ones.

The burn-in frames were not saved, so this cannot test the approach to the stationary state, only
whether the saved part is stationary. A second kind of starting state needs a new run.
"""

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--traj", action="append", required=True, help="segment folders of one trajectory, in run order, comma separated")
ap.add_argument("--out", required=True, help="report file (JSON), outside the repository")
ap.add_argument("--src", default=str(Path(__file__).resolve().parents[3]), help="repository or frozen copy that holds chromatin_studio")
ap.add_argument("--sep", type=int, default=515, help="separation of the probe pair in beads")
ap.add_argument("--edge", type=int, default=1000, help="beads left out at each chain end")
ap.add_argument("--seg", type=int, default=2000, help="start beads per chain segment (the unit of the error bars)")
ap.add_argument("--pair-stride", type=int, default=20, help="use every N-th start bead for the vector autocorrelation")
ap.add_argument("--separations", default="1,2,5,10,20,50,100,200,300,515,1000,2000")
ap.add_argument("--wall-onset-kb", type=float, default=448.0, help="separation at which this chain's sphere shortens distances")
ap.add_argument("--burn-in-units", type=float, default=None, help="burn-in before the first saved frame; default: from the manifest")
ap.add_argument("--discard-units", type=float, default=None,
                help="time from the start of each run that is left out as burn-in, the run's own unsaved burn-in included; "
                     "frames before it are dropped, per trajectory (default: every saved frame is used)")
ap.add_argument("--use-units", type=float, default=None, help="analyse at most this much time after the discarded part")
ap.add_argument("--windows", type=float, default=None,
                help="also report the mean-square distance of each trajectory in windows of this many time units since the start of its run")
ap.add_argument("--inner-fraction", type=float, default=None,
                help="count a pair only while the bead midway between its two beads lies in this inner fraction of the sphere's volume "
                     "(0.2: the inner fifth, as wall_profile.py); default: every pair")
ap.add_argument("--sphere-radius", type=float, default=None, help="sphere radius in bead units; default: from the number of beads at density 0.3")
ap.add_argument("--window-separations", default="50,100,515", help="separations of the window table besides --sep; each must be in --separations")
a = ap.parse_args()
sys.path.insert(0, a.src)
from chromatin_studio import sampling  # noqa: E402

SEPARATIONS = [int(x) for x in a.separations.split(",")]
WINDOW_SEPARATIONS = sorted({a.sep, *(int(x) for x in a.window_separations.split(",") if x.strip())}) if a.windows else []
if a.windows is not None and not a.windows > 0:
    raise SystemExit("--windows must be a positive time")
for separation in WINDOW_SEPARATIONS:
    if separation != a.sep and separation not in SEPARATIONS:
        raise SystemExit(f"--window-separations: {separation} is not in --separations")


SELECTING = a.inner_fraction is not None
if SELECTING and not 0.0 < a.inner_fraction <= 1.0:
    raise SystemExit("--inner-fraction needs a value above 0 and up to 1")
DENSITY = 0.3          # beads per unit volume of the 1 kb presets; the sphere's nominal radius follows from it


def load(folders):
    """Frames of one trajectory as a list of memory maps, repeats at the joins dropped."""
    parts, joins, manifests = [], [], []
    for folder in folders:
        manifest = json.load(open(os.path.join(folder, "manifest.json")))
        beads = int(manifest["beads"])
        path = os.path.join(folder, "coords.f32")
        whole = os.path.getsize(path) // (beads * 3 * 4)
        frames = np.memmap(path, dtype=np.float32, mode="r", shape=(whole, beads, 3))
        if parts:
            last, first = np.asarray(parts[-1][-1], dtype=np.float64), np.asarray(frames[0], dtype=np.float64)
            step = float(np.sqrt(np.mean(np.sum((first - last) ** 2, axis=1))))
            before = np.asarray(parts[-1][-2], dtype=np.float64) if len(parts[-1]) > 1 else None
            usual = None if before is None else float(np.sqrt(np.mean(np.sum((last - before) ** 2, axis=1))))
            repeat = bool(step == 0.0 or (usual is not None and step < 1e-3 * usual))
            joins.append({"after": os.path.basename(os.path.normpath(folders[len(parts) - 1])),
                          "before": os.path.basename(os.path.normpath(folder)),
                          "rms_displacement_across_join": step, "rms_displacement_usual_frame": usual,
                          "ratio": None if not usual else step / usual, "repeated_frame_dropped": repeat})
            if repeat:
                frames = frames[1:]
        parts.append(frames)
        manifests.append(manifest)
    return parts, joins, manifests


def start_kind(manifests):
    """Kind of starting state of a trajectory: run_70k.py records it from 2026-12-29 on; every earlier run began from the walk."""
    return (manifests[0].get("start") or {}).get("kind", "walk")


def window(parts, first, count):
    """Frames ``first`` to ``first + count`` of a trajectory held in parts."""
    out, at = [], 0
    for part in parts:
        lo, hi = max(first - at, 0), min(first + count - at, len(part))
        if hi > lo:
            out.append(part[lo:hi])
        at += len(part)
    return out


def frames_of(parts):
    for part in parts:
        for start in range(0, len(part), 100):
            yield np.asarray(part[start:start + 100], dtype=np.float32)


def analyze(folders):
    parts, joins, manifests = load(folders)
    first = manifests[0]
    beads, interval = int(first["beads"]), float(first["frame_interval_reduced"])
    burn = first.get("burn_in") or {}
    burn_units = a.burn_in_units
    if burn_units is None:
        burn_units = burn.get("end_time", burn.get("units"))
        if burn_units is None and burn.get("end_step") is not None:
            burn_units = float(burn["end_step"]) * float(first["dt"])
    saved, dropped = sum(len(p) for p in parts), 0
    if a.discard_units is not None:
        dropped = min(saved, max(0, math.ceil((a.discard_units - (burn_units or 0.0)) / interval - 1e-9)))
    keep = saved - dropped if a.use_units is None else min(saved - dropped, int(a.use_units / interval + 1e-9) + 1)
    if keep < 2:
        raise SystemExit(f"{folders[-1]}: fewer than 2 frames are left after --discard-units and --use-units")
    parts = window(parts, dropped, keep)
    first_time = (burn_units or 0.0) + dropped * interval           # time since the start of the run of the first analysed frame
    time_known = burn_units is not None
    burn_units = (burn_units or 0.0) + dropped * interval if (burn_units is not None or dropped) else None
    total = sum(len(p) for p in parts)
    starts = np.arange(a.edge, beads - a.edge - max(a.sep, max(SEPARATIONS)))
    if len(starts) < a.seg // 2:
        raise SystemExit("chain too short for --edge, --seg and the separations asked for")
    segments = [(k, min(k + a.seg, len(starts))) for k in range(0, len(starts), a.seg)]
    segments = [s for s in segments if s[1] - s[0] >= a.seg // 2]
    picked = starts[::a.pair_stride]
    vectors = np.empty((total, len(picked), 3), dtype=np.float32)
    r2_probe = np.empty((len(segments), total))                          # <R^2(sep)> per chain segment and frame
    r2_scales = np.empty((len(SEPARATIONS), len(segments), total))
    # With a selection: the counted pairs per chain segment and frame (the weight of that frame's mean), and for the
    # vectors whether each pair is counted in each frame. A frame without a counted pair has a mean of NaN and weight 0.
    radius = inner = None
    w_probe = w_scales = inside_vectors = None
    if SELECTING:
        radius = a.sphere_radius if a.sphere_radius is not None else (3.0 * beads / (4.0 * math.pi * DENSITY)) ** (1.0 / 3.0)
        inner = a.inner_fraction ** (1.0 / 3.0) * radius
        w_probe, w_scales = np.empty_like(r2_probe), np.empty_like(r2_scales)
        inside_vectors = np.empty((total, len(picked)), dtype=bool)
    row = 0
    for block in frames_of(parts):
        n = len(block)
        vectors[row:row + n] = block[:, picked + a.sep] - block[:, picked]
        if SELECTING:
            within = np.einsum("fbi,fbi->fb", block, block) <= inner * inner                # frames x beads
            inside_vectors[row:row + n] = within[:, picked + a.sep // 2]
        for j, s in enumerate([a.sep] + SEPARATIONS):
            d = (block[:, starts + s] - block[:, starts]).astype(np.float64)
            sq = np.sum(d * d, axis=2)                                   # frames x start beads
            if SELECTING:
                counted = within[:, starts + s // 2]
                count = np.stack([counted[:, lo:hi].sum(axis=1) for lo, hi in segments]).astype(np.float64)
                total_sq = np.stack([(sq[:, lo:hi] * counted[:, lo:hi]).sum(axis=1) for lo, hi in segments])
                with np.errstate(invalid="ignore", divide="ignore"):
                    per_segment = np.where(count > 0, total_sq / count, np.nan)
                (w_probe if j == 0 else w_scales[j - 1])[:, row:row + n] = count
            else:
                per_segment = np.stack([sq[:, lo:hi].mean(axis=1) for lo, hi in segments])
            if j == 0:
                r2_probe[:, row:row + n] = per_segment
            else:
                r2_scales[j - 1, :, row:row + n] = per_segment
        row += n
    return {"start": start_kind(manifests), "frames_saved": int(saved), "frames_dropped_as_burn_in": int(dropped), "folders": [os.path.basename(os.path.normpath(f)) for f in folders], "seed": first.get("seed"), "dt": first.get("dt"),
            "beads": beads, "frames": int(total), "frame_interval": interval, "joins": joins, "burn_in_units": burn_units,
            "first_frame_time": float(first_time), "start_time_known": bool(time_known),
            "segments": len(segments), "vectors": vectors, "r2_probe": r2_probe, "r2_scales": r2_scales,
            "w_probe": w_probe, "w_scales": w_scales, "inside_vectors": inside_vectors, "sphere_radius": radius, "inner_radius": inner}


def time_mean(series, weights, lo=None, hi=None):
    """Per chain segment, the mean over frames ``lo`` to ``hi``. With a selection (``weights``: counted pairs per frame)
    it is the mean over the counted pair-frames, and NaN for a segment that has none in that stretch."""
    if weights is None:
        return series[:, lo:hi].mean(axis=1)
    w = weights[:, lo:hi]
    total = w.sum(axis=1)
    sums = np.sum(np.where(w > 0, series[:, lo:hi], 0.0) * w, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(total > 0, sums / total, np.nan)


def selected_relaxation(runs, interval, level=math.exp(-1.0)):
    """``sampling.vector_relaxation`` for selected pairs: the product v(t) . v(t + lag) of a pair counts once for each of
    its two end frames at which the pair is inside. With every pair inside it is the same estimate."""
    samples = min(len(r["vectors"]) for r in runs)
    size = 1 << int(math.ceil(math.log2(2 * samples)))
    ones = np.fft.rfft(np.ones(samples), size)
    top, bottom = np.zeros(size // 2 + 1), np.zeros(size // 2 + 1)
    for r in runs:
        for lo in range(0, r["vectors"].shape[1], 32):                 # a few pairs at a time: the transforms are large
            v = r["vectors"][:samples, lo:lo + 32].astype(np.float64)
            m = r["inside_vectors"][:samples, lo:lo + 32].astype(np.float64)
            spectrum, masked = np.fft.rfft(v, size, axis=0), np.fft.rfft(v * m[:, :, None], size, axis=0)
            top += 2.0 * np.sum((np.conjugate(masked) * spectrum).real, axis=(1, 2))
            bottom += 2.0 * np.sum((np.conjugate(np.fft.rfft(m, size, axis=0)) * ones[:, None]).real, axis=1)
    usable = max(2, samples // 2)
    weight = np.fft.irfft(bottom, size)[:usable]
    if weight.min() <= 0.5:
        raise SystemExit("--inner-fraction: no counted pair at some lag; the selection is too narrow for these frames")
    acf = np.fft.irfft(top, size)[:usable] / weight
    acf = acf / acf[0]
    duration = (samples - 1) * float(interval)
    below = np.nonzero(acf <= level)[0]
    tau = None
    if below.size and below[0] > 0:
        k = int(below[0])
        tau = float((k - 1 + (acf[k - 1] - level) / (acf[k - 1] - acf[k])) * interval)
    return {"tau": tau, "resolved": bool(tau is not None and duration >= sampling.RESOLVED_TAU * tau), "duration": duration,
            "duration_over_tau": None if tau is None else duration / tau, "lower_bound": None if tau is not None else duration / 2.0,
            "acf": acf.tolist(), "lags": (np.arange(usable) * float(interval)).tolist()}


def paired(first, second):
    """Second minus first over chain segments: relative difference and z. Segments without a value in either are left out."""
    both = np.isfinite(first) & np.isfinite(second)
    first, second = first[both], second[both]
    diff = second - first
    sem = float(diff.std(ddof=1) / math.sqrt(len(diff))) if len(diff) > 1 else None
    mean = float(first.mean())
    return {"first": mean, "second": float(second.mean()), "relative_difference": float(diff.mean() / mean),
            "z": None if not sem else float(diff.mean() / sem), "segments": int(len(diff))}


runs = [analyze(t.split(",")) for t in a.traj]
interval = runs[0]["frame_interval"]
frames = min(r["frames"] for r in runs)

# 2. relaxation of the probe vector: each trajectory is one replica
if SELECTING:
    relaxation = selected_relaxation(runs, interval)
    per_run = [selected_relaxation([r], interval) for r in runs]
else:
    relaxation = sampling.vector_relaxation(np.stack([r["vectors"][:frames] for r in runs]), interval)
    per_run = [sampling.vector_relaxation(r["vectors"], interval) for r in runs]
acf, lags = np.asarray(relaxation["acf"]), np.asarray(relaxation["lags"])
at = {f"{fraction:g}": {"lag": float(lags[int(fraction * (len(lags) - 1))]), "acf": float(acf[int(fraction * (len(lags) - 1))])}
      for fraction in (0.1, 0.25, 0.5, 1.0)}

# 3. drift of <R^2> at the probe separation over chain segments of both trajectories
probe = np.concatenate([r["r2_probe"][:, :frames] for r in runs])                  # segments x frames
probe_w = np.concatenate([r["w_probe"][:, :frames] for r in runs]) if SELECTING else None
half, quarter = frames // 2, frames // 4
drift = paired(time_mean(probe, probe_w, 0, half), time_mean(probe, probe_w, half, 2 * half))
if SELECTING:
    quarters = [float(np.nanmean(time_mean(probe, probe_w, k * quarter, (k + 1) * quarter))) for k in range(4)]
    # the series for R-hat and the integrated time: a frame in which a segment has no counted pair takes that segment's mean
    own = time_mean(probe, probe_w)
    kept = np.isfinite(own)
    empty_frames = int(np.sum(probe_w[kept] <= 0))
    filled = np.where(probe_w[kept] > 0, probe[kept], own[kept][:, None])
    diagnostics = sampling.series_diagnostics(filled, interval)
else:
    quarters = [float(probe[:, k * quarter:(k + 1) * quarter].mean()) for k in range(4)]
    diagnostics = sampling.series_diagnostics(probe, interval)

# 4. every scale: first tenth against last tenth
tenth = max(1, frames // 10)
scales = []
for j, s in enumerate(SEPARATIONS):
    values = np.concatenate([r["r2_scales"][j][:, :frames] for r in runs])
    weights = np.concatenate([r["w_scales"][j][:, :frames] for r in runs]) if SELECTING else None
    scales.append({"separation_beads": s, **paired(time_mean(values, weights, 0, tenth), time_mean(values, weights, frames - tenth, frames))})
tested = [x for x in scales if x["z"] is not None]
worst = max(tested, key=lambda x: abs(x["z"])) if tested else None

# 7. every scale over the whole analysed run: mean and standard error over chain segments, all trajectories and each kind of start
def over_segments(values):
    values = values[np.isfinite(values)]              # with a selection: a chain segment without a counted pair has no value
    if not len(values):
        return {"mean": None, "sem": None, "segments": 0}
    return {"mean": float(values.mean()), "sem": float(values.std(ddof=1) / math.sqrt(len(values))) if len(values) > 1 else None,
            "segments": int(len(values))}


def series_at(run, separation):
    """<R^2(separation)> of one trajectory, chain segments x analysed frames."""
    return run["r2_probe"] if separation == a.sep else run["r2_scales"][SEPARATIONS.index(separation)]


def weights_at(run, separation):
    """The counted pairs behind ``series_at`` (None without a selection)."""
    if not SELECTING:
        return None
    return run["w_probe"] if separation == a.sep else run["w_scales"][SEPARATIONS.index(separation)]


whole = []
for s in sorted({a.sep, *SEPARATIONS}):
    means = [time_mean(series_at(r, s), weights_at(r, s), 0, frames) for r in runs]
    whole.append({"separation_beads": s, **over_segments(np.concatenate(means)),
                  "by_start": {kind: over_segments(np.concatenate([m for r, m in zip(runs, means) if r["start"] == kind]))
                               for kind in sorted({r["start"] for r in runs})}})

# 8. windows of time since the start of each run (every analysed frame of each trajectory, not cut to the shortest)
windows = None
if a.windows:
    windows = {"window_units": float(a.windows), "separations_beads": WINDOW_SEPARATIONS, "trajectories": [],
               "note": "time counts from the start of each run, its unsaved burn-in included; errors are over chain segments of one "
                       "trajectory at one time, so neighbouring windows of a trajectory are not independent samples"}
    for r in runs:
        times = r["first_frame_time"] + np.arange(r["frames"]) * r["frame_interval"]
        index = np.floor(times / a.windows + 1e-9).astype(int)
        rows = []
        for k in range(int(index.min()), int(index.max()) + 1):
            inside = np.flatnonzero(index == k)
            if not len(inside):
                continue
            lo, hi = int(inside[0]), int(inside[-1]) + 1
            rows.append({"from": float(k * a.windows), "to": float((k + 1) * a.windows), "frames": int(hi - lo),
                         "complete": bool(hi - lo >= int(round(a.windows / r["frame_interval"]))),
                         "mean_square_distance": {str(s): over_segments(time_mean(series_at(r, s), weights_at(r, s), lo, hi)) for s in WINDOW_SEPARATIONS}})
        windows["trajectories"].append({"folder": r["folders"][-1], "start": r["start"], "seed": r["seed"],
                                        "start_time_known": r["start_time_known"], "rows": rows})

# 5. the label
production = (frames - 1) * interval
tau = relaxation["tau"] if relaxation["tau"] is not None else relaxation["lower_bound"]
known = [r["burn_in_units"] for r in runs if r["burn_in_units"] is not None]
burn_units = min(known) if len(known) == len(runs) else None          # the trajectory with the least time left out decides

# 6. two families of starting states: <R^2> at the probe separation, time average per chain segment, family against family
kinds = sorted({r["start"] for r in runs})
starts = {"kinds": {r["folders"][-1]: r["start"] for r in runs}, "z": None, "families": {}}
by_kind = {kind: np.concatenate([time_mean(r["r2_probe"], r["w_probe"], 0, frames) for r in runs if r["start"] == kind]) for kind in kinds}
for kind, values in by_kind.items():
    values = values[np.isfinite(values)]
    starts["families"][kind] = {"mean": float(values.mean()), "sem": float(values.std(ddof=1) / math.sqrt(len(values))), "segments": int(len(values))}
if len(kinds) == 2:
    one, two = (starts["families"][kind] for kind in kinds)
    starts.update(relative_difference=float((two["mean"] - one["mean"]) / one["mean"]), second_minus_first=kinds[::-1],
                  z=float((two["mean"] - one["mean"]) / math.hypot(one["sem"], two["sem"])),
                  degrees_of_freedom=sampling.welch_freedom(one["sem"], one["segments"], two["sem"], two["segments"]))
block = sampling.grade(
    kind="steady_state", scale="production", tau=tau, tau_source="measured", tau_resolved=relaxation["resolved"],
    burn_in=burn_units, production=production, replicas=sum(r["segments"] for r in runs), independent_starts=True,
    reference=True, drift_z=drift["z"], drift_freedom=None if drift["z"] is None else drift["segments"] - 1,
    rhat=diagnostics["rhat"], start_z=starts["z"], start_freedom=starts.get("degrees_of_freedom"), tests=1,
    largest_separation_kb=float(a.sep), wall_onset_kb=a.wall_onset_kb, provenance_clean=True,
    recorded={"time_step": "0.004 against 0.002 within 0.8% on the 2,000-bead chain with the same forces (PROJECT_STATUS 2026-12-06)"},
    not_applicable={"precision": "a fitted estimate reported with its own interval"})

report = {
    "what": "Sampling quality of the 70,000-bead clock trajectories, from saved frames",
    "standard_version": sampling.STANDARD_VERSION, "separation_beads": a.sep, "frame_interval": interval,
    "frames_used": int(frames), "production_time_units": production, "burn_in_time_units": burn_units,
    "trajectories": [{k: v for k, v in r.items() if k not in ("vectors", "r2_probe", "r2_scales", "w_probe", "w_scales", "inside_vectors",
                                                              "sphere_radius", "inner_radius")} for r in runs],
    "repeated_frames_dropped": int(sum(j["repeated_frame_dropped"] for r in runs for j in r["joins"])),
    "relaxation": {"tau": relaxation["tau"], "resolved": relaxation["resolved"], "lower_bound": relaxation["lower_bound"],
                   "duration_over_tau": relaxation["duration_over_tau"], "per_trajectory_tau": [p["tau"] for p in per_run],
                   "autocorrelation_at_fraction_of_longest_lag": at, "pairs_per_trajectory": int(runs[0]["vectors"].shape[1]),
                   "note": "No mean is removed. The longest lag is half the run. A value near 1 at the longest lag means the 515-bead "
                           "vectors hardly turned over: the average then rests on the starting ensemble of chain segments, not on time."},
    "drift_probe": {**drift, "quarters": quarters, "integrated_time": diagnostics["tau_int"],
                    "integrated_time_resolved": diagnostics["tau_int_resolved"], "split_rhat_over_segments": diagnostics["rhat"]},
    "starts": starts,
    "all_scales_first_tenth_against_last_tenth": scales,
    "all_scales_mean": whole,
    "windows": windows,
    "largest_scale_difference": worst,
    "sampling": block,
}
if SELECTING:
    every = float(np.mean([r["inside_vectors"].mean() for r in runs]))
    report["pairs_counted"] = {
        "rule": "a pair counts in a frame while the bead midway along the chain between its two beads lies within inner_radius of the "
                "sphere's centre; time averages are over counted pair-frames; a product of the vector's autocorrelation counts once "
                "for each of its two end frames at which the pair is inside",
        "inner_fraction_of_volume": a.inner_fraction, "sphere_radius": runs[0]["sphere_radius"], "inner_radius": runs[0]["inner_radius"],
        "share_of_pair_frames_counted": every, "segments_without_a_counted_pair": int(np.sum(~kept)),
        "frames_of_a_segment_without_a_counted_pair": empty_frames,
        "note": "every number of this report is for the counted pairs; run without --inner-fraction for all pairs"}
Path(a.out).parent.mkdir(parents=True, exist_ok=True)
Path(a.out).write_text(json.dumps(report, indent=1), encoding="utf-8")

if SELECTING:
    counted = report["pairs_counted"]
    print(f"ONLY PAIRS AWAY FROM THE WALL count: middle bead in the inner {100 * a.inner_fraction:g}% of the sphere's volume (within "
          f"{counted['inner_radius']:.2f} of the centre; sphere radius {counted['sphere_radius']:.2f}); {100 * counted['share_of_pair_frames_counted']:.1f}% "
          f"of the pair-frames; chain segments without a counted pair: {counted['segments_without_a_counted_pair']}; frames in which a "
          f"segment has none (its own mean stands in for R-hat): {counted['frames_of_a_segment_without_a_counted_pair']}")
print(f"frames used {frames} per trajectory, every {interval:g} time units; repeated frames dropped: {report['repeated_frames_dropped']}")
for r in runs:
    for j in r["joins"]:
        ratio = "n/a" if j["ratio"] is None else f"{j['ratio']:.2f}"
        print(f"  join {j['after']} -> {j['before']}: displacement {ratio} of a usual frame step"
              + ("  (repeat, dropped)" if j["repeated_frame_dropped"] else ""))
if relaxation["tau"] is None:
    print(f"{a.sep}-bead vector: never fell to 1/e; still {at['1']['acf']:.2f} at lag {at['1']['lag']:,.0f} (lower bound on tau {relaxation['lower_bound']:,.0f})")
else:
    print(f"{a.sep}-bead vector: 1/e at {relaxation['tau']:,.0f} time units; run is {relaxation['duration_over_tau']:.1f} of those; resolved: {relaxation['resolved']}")
print(f"drift of <R^2({a.sep})>, second half against first: {100 * drift['relative_difference']:+.2f}% (z {drift['z']:+.2f} over {drift['segments']} chain segments)")
for r in runs:
    if r["frames_dropped_as_burn_in"] or r["frames"] < r["frames_saved"]:
        print(f"  {r['folders'][-1]} ({r['start']} start): {r['frames_dropped_as_burn_in']} of {r['frames_saved']} saved frames left out as burn-in, "
              f"{r['frames']} analysed; time left out since the start of the run {r['burn_in_units']:,.0f}")
if starts["z"] is None:
    print(f"starting states: one family only ({', '.join(kinds)})")
else:
    print(f"starting states, <R^2({a.sep})> {kinds[1]} against {kinds[0]}: {100 * starts['relative_difference']:+.2f}% (z {starts['z']:+.2f}; "
          + "; ".join(f"{kind} {v['mean']:.1f} +/- {v['sem']:.1f}, {v['segments']} segments" for kind, v in starts["families"].items()) + ")")
if worst:
    print(f"largest change between first and last tenth: {100 * worst['relative_difference']:+.2f}% at {worst['separation_beads']} beads (z {worst['z']:+.2f})")
if windows:
    print(f"<R^2> per window of {a.windows:,.0f} time units since the start of each run (mean +/- standard error over chain segments; * = window not full)")
    for trajectory in windows["trajectories"]:
        known = "" if trajectory["start_time_known"] else "; burn-in before the first frame unknown, time counted from the first frame"
        print(f"  {trajectory['folder']} ({trajectory['start']} start{known})")
        print("    " + f"{'time':>23s}" + "".join(f"{f'{s} beads':>20s}" for s in WINDOW_SEPARATIONS))
        for row in trajectory["rows"]:
            cells = "".join(f"{v['mean']:>12.1f} +/- {(v['sem'] or 0.0):<4.1f}" for v in (row["mean_square_distance"][str(s)] for s in WINDOW_SEPARATIONS))
            print("    " + f"{row['from']:>10,.0f} -{row['to']:>10,.0f}{' ' if row['complete'] else '*'}" + cells)
print(block["summary"])
for criterion in block["criteria"]:               # the summary leaves out the notes, e.g. that R-hat failed although the drift passed
    if criterion["id"] in block["unmet"] and criterion.get("note"):
        print(f"  {criterion['id']}: {criterion['note']}")
print(f"written: {a.out}")
