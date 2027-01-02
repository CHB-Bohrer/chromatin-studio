"""Fit a length and a time per reduced unit to the 150 kb pair of Mach et al. 2022.

Simulation: saved frames of a bare 1 kb chain (the 70,000-bead clock runs), every pair of
beads 150 apart that lies inside the chain. Experiment: the summary of the paper's source
data in ``references/mach2022/`` (cells without cohesin).

    python tools/calibration/mach2022/analyze_150k.py --traj DIR [--traj DIR ...] --out FOLDER

DIR is the last part of a trajectory (``manifest.json`` and ``coords.f32``; earlier parts
are found through the manifest, as in ``jusuf2026-clock/analyze_70k.py``), or all its parts
in run order separated by commas, as ``jusuf2026-clock/sampling_70k.py`` takes them.

What is fitted, in this order:

  length  from the mean-square distance: L = sqrt((measured - error) / simulated), where the
          error is the mean-square distance of the same locus seen in two colours;
  time    from the radial MSD, the mean of (d(t + lag) - d(t))^2 with d the 3D distance. The
          simulated distance is |L R + e| with a fresh Gaussian error e in every frame whose
          mean square is the measured one, so data and simulation go through one estimator.
          The time per unit is the shift along the lag axis that minimizes the root mean
          square of the log ratio over the fit window.

Errors are 95% ranges from resampling chain segments (pairs inside a segment are correlated).
The added error is sized once, with the length of all segments together; a resample or a single
trajectory rescales that curve with its own length, which moves the error's share by a few
percent of itself.
They do not include a drift during the run; ``--frames`` repeats the fit on part of the frames
to show one. The fit is repeated with the error scaled (``--error-scales``), because the time
depends on it: the measured curve is shallow, so a small change in height is a large change
in time. Read the printed range of times, not only the best value.

Pairs away from the wall (``--inner-fraction F``). The chain fills a sphere, and a pair near the
wall is shorter than the same pair in the middle (``jusuf2026-clock/wall_profile.py`` measures by
how much). With this option a pair counts, frame by frame, only while the bead midway along the
chain between its two beads lies in the inner fraction F of the sphere's volume (0.2: the inner
fifth, radius up to 0.585 of the sphere's, the definition of ``wall_profile.py`` and
docs/SOX2_LOCUS.md). The change of a pair over a lag counts once for each of its two end frames at
which the pair is inside. Chain segments are then averaged with the number of counted pair-frames
as weight. A pair that starts inside can reach the wall's zone during a long lag, so repeat the fit
with a smaller fraction before trusting a time at long lags. Without the option every pair counts,
as before, and the numbers do not change. Which pairs to compare with the measurement changes what
the clock means: that choice is the owner's.

Every result of this script is preliminary under docs/RESEARCH_GRADE.md unless the frames
cover 5 plus 10 measured relaxation times of the 150-bead vector
(``jusuf2026-clock/sampling_70k.py --sep 150`` measures that).
"""
from __future__ import annotations

import argparse
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DEFAULT_REFERENCE = os.path.join(ROOT, "references", "mach2022", "mach2022-150kb-summary.json")
# (label, condition whose distances set the length, where its radial MSD curve comes from)
DENSITY = 0.3          # beads per unit volume of the 1 kb presets; the sphere's nominal radius follows from it
ANALYSES = (("no CTCF sites, mean over tracks", "-CTCF-RAD21", "per_track"),
            ("CTCF sites, mean over tracks", "+CTCF-RAD21", "per_track"),
            ("no CTCF sites, authors' ensemble curve", "-CTCF-RAD21", "ensemble"))


class Frames:
    """All frames of a trajectory that was written in several parts."""

    def __init__(self, folder, allow_partial=False):
        listed = [part for part in folder.split(",") if part]      # "A,B,C": the parts in run order, given explicitly
        folder = listed[-1]
        with open(os.path.join(folder, "manifest.json"), encoding="utf-8") as handle:
            self.manifest = json.load(handle)
        if self.manifest["status"] != "complete" and not allow_partial:
            raise SystemExit(f"{folder}: status {self.manifest['status']}; pass --allow-partial to use its whole frames")
        self.beads = int(self.manifest["beads"])
        self.parts = []
        for part in (listed if len(listed) > 1 else list(self.manifest.get("previous_segments", [])) + [folder]):
            path = os.path.join(part, "coords.f32")
            whole = os.path.getsize(path) // (self.beads * 3 * 4)
            self.parts.append(np.memmap(path, dtype=np.float32, mode="r", shape=(whole, self.beads, 3)))
        self.bounds = np.cumsum([0] + [len(part) for part in self.parts])

    def __len__(self):
        return int(self.bounds[-1])

    def read(self, lo, hi, columns):
        out = []
        for j, part in enumerate(self.parts):
            a0, a1 = max(lo, self.bounds[j]), min(hi, self.bounds[j + 1])
            if a1 > a0:
                out.append(np.asarray(part[a0 - self.bounds[j]:a1 - self.bounds[j]][:, columns]))
        return np.concatenate(out)


def sphere_radius(beads, density=DENSITY):
    return (3.0 * float(beads) / (4.0 * math.pi * float(density))) ** (1.0 / 3.0)


def pooled(values, weights=None, index=None):
    """Mean over chain segments (first axis). ``weights``: the pair-frames each segment counted, when pairs are selected."""
    if index is not None:
        values, weights = values[index], (None if weights is None else weights[index])
    if weights is None:
        return values.mean(0)
    total = weights.sum(0)
    if np.any(total <= 0):
        raise ValueError("no selected pair in these chain segments")
    return (values * weights).sum(0) / total


def separation_vectors(folder, sep, edge, stride, frames_option, allow_partial, inner_radius=None):
    """Vectors between beads ``sep`` apart, shape (frames, pairs, 3), in bead units.

    With ``inner_radius`` also, as ``info["inside"]``, whether the bead midway along the chain between the two lies
    within that distance of the sphere's centre (the origin), per frame and pair."""
    frames = Frames(folder, allow_partial)
    first, last = 0, len(frames)
    if frames_option:
        lo, _, hi = frames_option.partition(":")
        first, last = int(lo or 0), min(int(hi or len(frames)), len(frames))
        if not 0 <= first < last:
            raise SystemExit("--frames START:STOP needs 0 <= START < STOP")
    starts = np.arange(edge, frames.beads - edge - sep, stride)
    if len(starts) == 0:
        raise SystemExit(f"{folder}: no pair {sep} beads apart lies {edge} beads inside the chain")
    vectors = np.empty((last - first, len(starts), 3), dtype=np.float32)
    inside = None if inner_radius is None else np.empty((last - first, len(starts)), dtype=bool)
    for s in range(first, last, 100):
        e = min(s + 100, last)
        vectors[s - first:e - first] = frames.read(s, e, starts + sep) - frames.read(s, e, starts)
        if inside is not None:
            middle = frames.read(s, e, starts + sep // 2).astype(np.float64)
            inside[s - first:e - first] = np.sum(middle * middle, axis=2) <= inner_radius ** 2
    manifest = frames.manifest
    return vectors, starts, {"inside": inside, "beads": frames.beads, "name": os.path.basename(os.path.normpath(folder.split(",")[-1])), "seed": manifest.get("seed"), "dt": manifest.get("dt"),
                             "burn_in": manifest.get("burn_in"), "frame_interval": float(manifest["frame_interval_reduced"]),
                             "frames": int(last - first), "first_frame": int(first), "parts": len(frames.parts),
                             "status": manifest["status"], "pairs": int(len(starts))}


def lag_weights(inside, offsets):
    """Per lag: for each pair and start frame, at how many of the lag's two end frames the pair is selected (0, 1 or 2)."""
    return [inside[o:].astype(np.float64) + inside[:-o] for o in offsets]


def weighted(values, weight):
    """(mean of ``values`` with ``weight``, total weight); a mean of 0 where nothing is selected (its weight says so)."""
    total = float(weight.sum())
    return (float(np.sum(values * weight)) / total if total > 0 else 0.0), total


def vector_products(vectors, offsets, inside=None):
    """Mean over pairs and time of R(t) . R(t + lag) for each lag; divided by <R^2> it is the vector's autocorrelation.

    With ``inside`` (frames x pairs, bool) only selected pairs count, and the weight of each lag is returned too."""
    v = vectors.astype(np.float64)
    if inside is None:
        return np.array([np.mean(np.sum(v[o:] * v[:-o], axis=2)) for o in offsets])
    rows = [weighted(np.sum(v[o:] * v[:-o], axis=2), w) for o, w in zip(offsets, lag_weights(inside, offsets))]
    return np.array([r[0] for r in rows]), np.array([r[1] for r in rows])


def segment_slices(starts, seg):
    """Groups of pairs whose first beads lie in the same stretch of ``seg`` beads."""
    keys = (starts - starts[0]) // seg
    slices = [np.flatnonzero(keys == k) for k in np.unique(keys)]
    full = max(len(s) for s in slices)
    return [s for s in slices if len(s) >= full // 2]


def radial_msd(vectors, offsets, error_sd, rng, inside=None):
    """Mean over pairs and time of (d(t + lag) - d(t))^2, d = |R + e|, e Gaussian with ``error_sd`` per axis.

    Returned with the mean and the mean square of d, which give the level the curve ends at, 2 Var(d).
    With ``inside`` (frames x pairs, bool) only selected pairs count (see the module text)."""
    noisy = vectors.astype(np.float64)
    if error_sd > 0:
        noisy = noisy + rng.normal(0.0, error_sd, noisy.shape)
    distance = np.sqrt(np.sum(noisy * noisy, axis=2))
    if inside is None:
        return np.array([np.mean((distance[o:] - distance[:-o]) ** 2) for o in offsets]), float(distance.mean()), float(np.mean(distance ** 2))
    curve = np.array([weighted((distance[o:] - distance[:-o]) ** 2, w)[0] for o, w in zip(offsets, lag_weights(inside, offsets))])
    return curve, weighted(distance, inside)[0], weighted(distance ** 2, inside)[0]


def fit_time(lag_units, msd_um2, lag_s, target_um2, window):
    """Time per unit that best maps the simulated curve onto the measured one over ``window`` (log RMSE)."""
    lag_s, target_um2 = np.asarray(lag_s, float), np.asarray(target_um2, float)
    use = (lag_s >= window[0]) & (lag_s <= window[1]) & (target_um2 > 0)
    if use.sum() < 3:
        raise ValueError("fewer than three measured lags inside the fit window")
    xe, ye = np.log(lag_s[use]), np.log(target_um2[use])
    xs, ys = np.log(np.asarray(lag_units, float)), np.log(np.asarray(msd_um2, float))
    lo, hi = xe.max() - xs[-1], xe.min() - xs[0]      # the whole window must lie inside the simulated lags
    if hi <= lo:
        raise ValueError("the simulated lags cannot cover the fit window at any time per unit")
    grid = np.linspace(lo, hi, 801)

    def rmse(log_time):
        return float(np.sqrt(np.mean((np.interp(xe - log_time, xs, ys) - ye) ** 2)))

    values = np.array([rmse(g) for g in grid])
    k = int(np.argmin(values))
    a, b = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    for _ in range(60):                               # golden-section refinement inside the bracketing cells
        c, d = b - 0.618 * (b - a), a + 0.618 * (b - a)
        if rmse(c) < rmse(d):
            b = d
        else:
            a = c
    best = 0.5 * (a + b)
    predicted = np.interp(xe - best, xs, ys)
    near = grid[values <= values.min() + 0.01]        # times that fit almost as well: how flat the minimum is
    return {"time_s": float(math.exp(best)), "log_rmse": rmse(best), "boundary_optimum": bool(k in (0, len(grid) - 1)),
            "time_s_feasible": [float(math.exp(lo)), float(math.exp(hi))],
            "time_s_within_0p01_log_rmse": [float(math.exp(near.min())), float(math.exp(near.max()))],
            "simulation_slope": float(np.polyfit(xe, predicted, 1)[0]), "experimental_slope": float(np.polyfit(xe, ye, 1)[0]),
            "mean_log_bias": float(np.mean(predicted - ye)), "lags_fitted": int(use.sum()),
            "profile": {"time_s": [float(math.exp(g)) for g in grid[::20]], "log_rmse": [float(v) for v in values[::20]]}}


def measured_curve(reference, condition, source):
    if source == "ensemble":
        curve = reference["radial_msd_ensemble_targeted_pair"]["RAD21_depleted"]
        return curve["lag_s"], curve["radial_msd_um2"]
    curve = reference["radial_msd_per_track_mean_by_condition"][condition]
    return curve["lag_s"], curve["mean_um2"]


def quantiles(values):
    return [float(np.percentile(values, q)) for q in (2.5, 50, 97.5)]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--traj", action="append", required=True, help="last part of a trajectory, or all parts in run order separated by commas; repeat for more trajectories")
    parser.add_argument("--out", required=True, help="output folder (outside the repository)")
    parser.add_argument("--reference", default=DEFAULT_REFERENCE, help="summary of the measurement (default: references/mach2022/)")
    parser.add_argument("--sep", type=int, default=150, help="beads between the two loci")
    parser.add_argument("--window", default="30,300", help="fit window for the time, seconds")
    parser.add_argument("--frames", default=None, help="START:STOP, use only these frames of each trajectory")
    parser.add_argument("--edge", type=int, default=1000, help="beads left out at each chain end")
    parser.add_argument("--seg", type=int, default=2000, help="length in beads of the chain segments that are resampled")
    parser.add_argument("--pair-stride", type=int, default=10, help="use every n-th start bead")
    parser.add_argument("--lags", type=int, default=60)
    parser.add_argument("--bootstrap", type=int, default=400)
    parser.add_argument("--error-scales", default="1,0.75,1.25", help="multiples of the measured mean-square error; the first is the fit")
    parser.add_argument("--allow-partial", action="store_true")
    parser.add_argument("--inner-fraction", type=float, default=None,
                        help="count a pair only while the bead midway between its two beads lies in this inner fraction of the sphere's volume "
                             "(0.2: the inner fifth, as wall_profile.py); default: every pair")
    parser.add_argument("--sphere-radius", type=float, default=None, help="sphere radius in bead units; default: from the number of beads at density 0.3")
    parser.add_argument("--seed", type=int, default=11, help="seed of the added localization error and of the resampling")
    parser.add_argument("--tracks-report", default=None, help="tracks-150kb-report.json of analyze_tracks.py: also fit the time from the SHAPE of the vector MSD")
    parser.add_argument("--shape-window", default="30,300;30,150", help="fit windows of the shape fit, seconds; several separated by ;")
    parser.add_argument("--shape-groups", default=None, help="groups of the tracks report to fit, comma separated (default: those that reproduce the two published conditions without cohesin)")
    parser.add_argument("--free-error-steps", type=int, default=81, help="number of in-plane errors tried when the error is left free")
    parser.add_argument("--xy-error-factors", default="1,0,4", help="multiples of sigma_x^2 + sigma_y^2 (from the tracks) assumed as the in-plane error")
    args = parser.parse_args(argv)

    with open(args.reference, encoding="utf-8") as handle:
        reference = json.load(handle)
    window = tuple(float(x) for x in args.window.split(","))
    scales = [float(x) for x in args.error_scales.split(",")]
    error_ms = float(reference["control_same_locus"]["mean_square_um2"])
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out, exist_ok=True)

    selecting = args.inner_fraction is not None
    if selecting and not 0.0 < args.inner_fraction <= 1.0:
        raise SystemExit("--inner-fraction needs a value above 0 and up to 1")
    runs, inner_radius, radius = [], None, args.sphere_radius
    for folder in args.traj:
        if selecting:
            if radius is None:
                radius = sphere_radius(Frames(folder, args.allow_partial).beads)
            inner_radius = args.inner_fraction ** (1.0 / 3.0) * radius
        vectors, starts, info = separation_vectors(folder, args.sep, args.edge, args.pair_stride, args.frames, args.allow_partial, inner_radius)
        info["segments"] = segment_slices(starts, args.seg)
        info["vectors"] = vectors
        squares = [np.sum(vectors[:, s].astype(np.float64) ** 2, axis=2) for s in info["segments"]]
        info["seg_r2_all"] = np.array([float(np.mean(sq)) for sq in squares])          # every pair, whatever is selected
        if selecting:
            rows = [weighted(sq, info["inside"][:, s]) for sq, s in zip(squares, info["segments"])]
            info["seg_r2"], info["seg_w"] = np.array([r[0] for r in rows]), np.array([r[1] for r in rows])
        else:
            info["seg_r2"], info["seg_w"] = info["seg_r2_all"], None
        del squares
        runs.append(info)
    if len({run["frame_interval"] for run in runs}) != 1:
        raise SystemExit("trajectories need the same frame spacing")
    frames, interval = min(run["frames"] for run in runs), runs[0]["frame_interval"]      # lags reach half the shortest one
    offsets = np.unique(np.rint(np.geomspace(1, frames // 2, args.lags)).astype(int))
    lag_units = offsets * interval
    seg_r2 = np.concatenate([run["seg_r2"] for run in runs])
    seg_r2_all = np.concatenate([run["seg_r2_all"] for run in runs])
    seg_w = np.concatenate([run["seg_w"] for run in runs]) if selecting else None       # selected pair-frames per chain segment
    owner = np.concatenate([np.full(len(run["seg_r2"]), i) for i, run in enumerate(runs)])
    if selecting and np.any(seg_w <= 0):
        print(f"{int(np.sum(seg_w <= 0))} of {len(seg_w)} chain segments never have a pair inside; they carry no weight")

    def r2_of(index=None):                            # <R^2> of the counted pairs over these chain segments
        return float(pooled(seg_r2, seg_w, index))

    def r2_error():
        if len(seg_r2) < 2:
            return None
        if seg_w is None:
            return float(seg_r2.std(ddof=1) / math.sqrt(len(seg_r2)))
        used = seg_w > 0
        n = int(used.sum())
        if n < 2:
            return None
        return float(math.sqrt(n / (n - 1.0) * np.sum((seg_w[used] * (seg_r2[used] - r2_of())) ** 2)) / seg_w.sum())

    report = {"what": "length and time per reduced unit fitted to the 150 kb pair of Mach et al. 2022 (cells without cohesin)",
              "sampling_label": "preliminary unless the frames cover 5 + 10 measured relaxation times of the vector at this separation "
                                "(docs/RESEARCH_GRADE.md; measure with jusuf2026-clock/sampling_70k.py --sep)",
              "reference": os.path.basename(args.reference), "separation_beads": args.sep, "window_s": list(window),
              "frames_option": args.frames, "pair_stride": args.pair_stride, "segment_beads": args.seg, "error_mean_square_um2": error_ms,
              "error_scales": scales, "seed": args.seed, "lag_units": [float(v) for v in lag_units],
              "trajectories": [dict({k: v for k, v in run.items() if k not in ("vectors", "segments", "seg_r2", "seg_r2_all", "seg_w", "inside", "beads")},
                                    chain_segments=len(run["seg_r2"]), R2=float(pooled(run["seg_r2"], run["seg_w"])),
                                    **({"R2_every_pair": float(run["seg_r2_all"].mean()),
                                        "share_of_pair_frames_counted": float(run["inside"].mean())} if selecting else {}))
                               for run in runs],
              "R2_all": r2_of(), "R2_sem_over_segments": r2_error(),
              "fits": []}
    if selecting:
        share = float(sum(run["inside"].sum() for run in runs) / sum(run["inside"].size for run in runs))
        report["pairs_counted"] = {
            "rule": "a pair counts in a frame while the bead midway along the chain between its two beads lies within inner_radius of the "
                    "sphere's centre; a change over a lag counts once for each of its two end frames at which the pair is inside; chain "
                    "segments are weighted by their counted pair-frames",
            "inner_fraction_of_volume": args.inner_fraction, "sphere_radius": radius, "inner_radius": inner_radius,
            "share_of_pair_frames_counted": share, "R2_counted": r2_of(), "R2_every_pair": float(seg_r2_all.mean()),
            "every_pair_over_counted": float(seg_r2_all.mean() / r2_of()),
            "note": "R2_all, the lengths and the times of this report are those of the counted pairs"}

    curves = {}                                       # (condition, scale) -> per segment: radial MSD, mean and mean square of d (bead units)

    def curves_for(condition, scale, length_um):
        key = (condition, scale)
        if key not in curves:
            sd = math.sqrt(error_ms * scale / 3.0) / length_um
            rows = [radial_msd(run["vectors"][:, s], offsets, sd, rng, None if run["inside"] is None else run["inside"][:, s])
                    for run in runs for s in run["segments"]]
            curves[key] = (np.array([r[0] for r in rows]), np.array([r[1] for r in rows]), np.array([r[2] for r in rows]))
        return curves[key]

    # The vector's autocorrelation C(lag): what the measured vector MSD can be compared with by shape alone.
    if selecting:
        products = [vector_products(run["vectors"][:, s], offsets, run["inside"][:, s]) for run in runs for s in run["segments"]]
        seg_dot, seg_lag_w = np.array([p[0] for p in products]), np.array([p[1] for p in products])
    else:
        seg_dot = np.concatenate([np.array([vector_products(run["vectors"][:, s], offsets) for s in run["segments"]]) for run in runs])
        seg_lag_w = None                              # per chain segment and lag: the weight of the selected pairs

    def lag_mean(values, index=None):                 # mean over chain segments of a curve over the lags
        return pooled(values, seg_lag_w, index)

    acf = lag_mean(seg_dot) / r2_of()
    report["vector_autocorrelation"] = {"lag_units": [float(v) for v in lag_units], "acf": [float(v) for v in acf],
                                        "note": "no mean removed; pairs pooled over chain segments of all trajectories"}
    report["shape_fits"] = []
    if args.tracks_report:
        with open(args.tracks_report, encoding="utf-8") as handle:
            tracks = json.load(handle)
        shape_windows = [tuple(float(v) for v in part.split(",")) for part in args.shape_window.split(";")]
        shape_rng = np.random.default_rng(args.seed + 1)             # its own stream: the fits below keep their numbers
        control_group = tracks["conditions"].get("control")
        track_error = float(tracks["groups"][control_group]["mean_square_um2"]) if control_group else error_ms
        named = {group: name for name, group in tracks["conditions"].items()}
        wanted = ([g.strip() for g in args.shape_groups.split(",")] if args.shape_groups
                  else [tracks["conditions"][c] for c in ("-CTCF-RAD21", "+CTCF-RAD21") if c in tracks["conditions"]])
        if not args.shape_groups:
            for condition in ("-CTCF-RAD21", "+CTCF-RAD21"):
                if condition not in tracks["conditions"]:
                    report["shape_fits"].append({"condition": condition, "skipped": "no group of the tracks report reproduces this condition"})
        xy_factors = [float(v) for v in args.xy_error_factors.split(",")]
        for key in wanted:
            if key not in tracks["groups"]:
                report["shape_fits"].append({"condition": key, "skipped": "no such group in the tracks report"})
                continue
            group = tracks["groups"][key]
            keep = [i for i, v in enumerate(group["vector_msd_um2"]) if v is not None]
            lag_s = np.array([group["lag_s"][i] for i in keep])
            by_axis = np.array([[row[i] for i in keep] for row in group["vector_msd_by_axis_um2"]], dtype=float)
            axis_square = np.array(group["mean_square_by_axis_um2"], dtype=float)
            sigma = group.get("mean_sigma_x_y_z_d_um")
            # Two readings of the same tracks. "xyz": all three axes, error = the same-locus control. "xy": the two axes in the
            # image plane, whose error is small; the pair is assumed isotropic, so <R^2> = 1.5 x the in-plane mean square.
            cases = [("xyz", by_axis.sum(0), float(axis_square.sum()), track_error * scale, f"control x{scale:g}", None) for scale in scales]
            xy_unit = float(sigma[0] ** 2 + sigma[1] ** 2) if sigma else 0.0
            for factor in (xy_factors if sigma else [0.0]):
                cases.append(("xy", by_axis[:2].sum(0), float(axis_square[:2].sum()), xy_unit * factor,
                              f"(sigma_x^2 + sigma_y^2) x{factor:g}", 1.5))
            for shape_window, (axes, vector_msd, square, error, error_label, isotropy) in [(w, c) for w in shape_windows for c in cases]:
                # MSD_vector = 2 <R^2> (1 - C) + 2 <e^2>, and the measured mean square is <R^2> + <e^2>
                loss = (vector_msd - 2 * error) / (2 * (square - error))
                entry = {"condition": named.get(key, key), "group": key, "axes": axes, "error_mean_square_um2": error, "error_assumed": error_label,
                         "window_s": list(shape_window), "lag_s": lag_s.tolist(), "measured_one_minus_acf": loss.tolist(),
                         "z_over_mean_xy": float(axis_square[2] / axis_square[:2].mean())}
                if isotropy:
                    entry["length_nm"] = 1000 * math.sqrt(isotropy * (square - error) / r2_of())
                try:
                    if np.any(loss[(lag_s >= shape_window[0]) & (lag_s <= shape_window[1])] <= 0):
                        raise ValueError("the error assumed is larger than the measured change at a lag inside the window")
                    entry.update(fit_time(lag_units, 1.0 - acf, lag_s, loss, shape_window))
                    times = []
                    for _ in range(args.bootstrap):
                        pick = shape_rng.choice(len(seg_r2), len(seg_r2))
                        try:
                            times.append(fit_time(lag_units, 1.0 - lag_mean(seg_dot, pick) / r2_of(pick), lag_s, loss, shape_window)["time_s"])
                        except ValueError:
                            pass
                    entry["bootstrap_segments_time_s"] = quantiles(times) if times else None
                except ValueError as error_text:
                    entry["time_error"] = str(error_text)
                report["shape_fits"].append(entry)
            # The in-plane error is not known from the deposit (its sigma columns are fit precisions). Leave it free: for
            # each assumed error the time is fitted as above; the error is the one whose curve has the simulated shape.
            for shape_window in shape_windows:
                inside = (lag_s >= shape_window[0]) & (lag_s <= shape_window[1])
                vector_msd, square = by_axis[:2].sum(0), float(axis_square[:2].sum())
                entry = {"condition": named.get(key, key), "group": key, "axes": "xy", "error_assumed": "free", "window_s": list(shape_window),
                         "lag_s": lag_s.tolist(), "z_over_mean_xy": float(axis_square[2] / axis_square[:2].mean())}
                scan = []
                if inside.sum() >= 3:
                    for error in np.linspace(0.0, 0.98 * vector_msd[inside].min() / 2, args.free_error_steps):
                        loss = (vector_msd - 2 * error) / (2 * (square - error))
                        try:
                            fit = fit_time(lag_units, 1.0 - acf, lag_s, loss, shape_window)
                        except ValueError:
                            continue
                        scan.append((float(error), fit, loss))
                if not scan:
                    entry["time_error"] = "no assumed error gives a curve that the simulated lags cover"
                    report["shape_fits"].append(entry)
                    continue
                rmse = np.array([fit["log_rmse"] for _, fit, _ in scan])
                k = int(np.argmin(rmse))
                error, fit, loss = scan[k]
                near = [i for i in range(len(scan)) if rmse[i] <= rmse[k] + 0.01]
                length = lambda e: 1000 * math.sqrt(1.5 * (square - e) / r2_of())
                entry.update(fit)
                entry.update({"error_mean_square_um2": error, "measured_one_minus_acf": loss.tolist(), "length_nm": length(error),
                              "error_at_edge_of_scan": bool(k in (0, len(scan) - 1)),
                              "almost_as_good": {"error_mean_square_um2": [scan[near[0]][0], scan[near[-1]][0]],
                                                 "time_s": [scan[near[0]][1]["time_s"], scan[near[-1]][1]["time_s"]],
                                                 "length_nm": [length(scan[near[0]][0]), length(scan[near[-1]][0])]},
                              "scan": {"error_mean_square_um2": [e for e, _, _ in scan], "time_s": [f["time_s"] for _, f, _ in scan],
                                       "log_rmse": rmse.tolist(), "boundary_optimum": [f["boundary_optimum"] for _, f, _ in scan]}})
                report["shape_fits"].append(entry)

    for label, condition, source in ANALYSES:
        measured_ms = float(reference["distance_by_condition"][condition]["mean_square_um2"])
        lag_s, target = measured_curve(reference, condition, source)
        for scale in scales:
            corrected = measured_ms - error_ms * scale
            entry = {"label": label, "condition": condition, "curve": source, "error_scale": scale,
                     "measured_mean_square_um2": measured_ms, "corrected_mean_square_um2": corrected}
            groups = [("all", np.arange(len(seg_r2)))] + ([(run["name"], np.flatnonzero(owner == i)) for i, run in enumerate(runs)]
                                                          if len(runs) > 1 and scale == scales[0] else [])
            length_all = math.sqrt(corrected / r2_of())                 # micrometres per bead unit
            seg_msd, seg_mean, seg_square = curves_for(condition, scale, length_all)
            # Where the curve ends: twice the variance of the distance. A fit by amplitude has a meaning only if the model's
            # distance, seen with the same error, spreads as widely as the measured one.
            simulated_plateau = 2.0 * (float(pooled(seg_square, seg_w)) - float(pooled(seg_mean, seg_w)) ** 2) * length_all ** 2
            measured_mean = reference["distance_by_condition"][condition].get("mean_um")
            measured_plateau = None if measured_mean is None else 2.0 * (measured_ms - float(measured_mean) ** 2)
            over = [float(t) for t, v in zip(lag_s, target) if v > 1.1 * simulated_plateau]      # 10%: the end of a curve is noisy
            entry["plateau"] = {"simulated_um2": float(simulated_plateau), "measured_twice_variance_um2": measured_plateau,
                                "measured_over_simulated": None if measured_plateau is None else float(measured_plateau / simulated_plateau),
                                "measured_curve_max_um2": float(max(target)),
                                "measured_curve_10pct_above_simulated_plateau_from_s": min(over) if over else None}
            for name, index in groups:
                length = math.sqrt(corrected / r2_of(index))
                result = {"length_nm": 1000 * length}
                try:
                    result.update(fit_time(lag_units, lag_mean(seg_msd, index) * length ** 2, lag_s, target, window))
                except ValueError as error:
                    result["time_error"] = str(error)
                if name == "all" and args.bootstrap and len(index) > 1:
                    lengths, times = [], []
                    for _ in range(args.bootstrap):
                        pick = rng.choice(index, len(index))
                        try:
                            boot_length = math.sqrt(corrected / r2_of(pick))
                        except ValueError:                # a resample of chain segments that never had a pair inside
                            continue
                        lengths.append(1000 * boot_length)
                        try:
                            times.append(fit_time(lag_units, lag_mean(seg_msd, pick) * boot_length ** 2, lag_s, target, window)["time_s"])
                        except ValueError:
                            pass
                    result["bootstrap_segments"] = {"n": args.bootstrap, "segments": int(len(index)), "length_nm": quantiles(lengths),
                                                    "time_s": quantiles(times) if times else None, "times_fitted": len(times)}
                entry[name] = result
            entry["simulated_radial_msd_um2"] = [float(v) for v in lag_mean(seg_msd) * length_all ** 2]
            report["fits"].append(entry)

    with open(os.path.join(args.out, "clock-150k-report.json"), "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=1, default=float)
    print(f"{len(runs)} trajectories, {' and '.join(str(run['frames']) for run in runs)} frames, {len(seg_r2)} chain segments, pairs {args.sep} beads apart; "
          f"<R2({args.sep})> = {r2_of():.1f} bead units squared")
    if selecting:
        counted = report["pairs_counted"]
        print(f"ONLY PAIRS AWAY FROM THE WALL count: middle bead in the inner {100 * args.inner_fraction:g}% of the sphere's volume "
              f"(within {inner_radius:.2f} of the centre; sphere radius {radius:.2f}); {100 * counted['share_of_pair_frames_counted']:.1f}% of the "
              f"pair-frames; <R2> of every pair {counted['R2_every_pair']:.1f}, every pair over counted {counted['every_pair_over_counted']:.3f}")
    for entry in report["fits"]:
        for name in [k for k in entry if isinstance(entry[k], dict) and "length_nm" in entry[k]]:
            r = entry[name]
            line = f"[{entry['label']}; error x{entry['error_scale']:g}; {name}] length {r['length_nm']:.2f} nm"
            if "time_s" in r:
                low, high = r["time_s_within_0p01_log_rmse"]
                line += (f"; time {1000 * r['time_s']:.3f} ms per unit (almost as good: {1000 * low:.2f} to {1000 * high:.2f}); log RMSE {r['log_rmse']:.3f}; "
                         f"slope sim/exp {r['simulation_slope']:.3f}/{r['experimental_slope']:.3f}; boundary {r['boundary_optimum']}")
            else:
                line += f"; no time: {r['time_error']}"
            boot = r.get("bootstrap_segments")
            if boot:
                line += f"; 95% length {boot['length_nm'][0]:.2f}-{boot['length_nm'][2]:.2f}"
                if boot["time_s"]:
                    line += f", time {1000 * boot['time_s'][0]:.2f}-{1000 * boot['time_s'][2]:.2f} ms"
            print(line)
    for entry in report["fits"]:
        if entry["error_scale"] == scales[0]:
            plateau = entry["plateau"]
            line = f"[{entry['label']}] level the curve ends at, 2 Var(d): simulation {plateau['simulated_um2']:.4f} um2"
            if plateau["measured_twice_variance_um2"] is not None:
                line += f", measurement {plateau['measured_twice_variance_um2']:.4f} (ratio {plateau['measured_over_simulated']:.2f})"
            if plateau["measured_curve_10pct_above_simulated_plateau_from_s"] is not None:
                line += (f"; the measured curve lies more than 10% above the simulation's level from {plateau['measured_curve_10pct_above_simulated_plateau_from_s']:g} s on: "
                         "no time per unit can match its amplitude, read the fitted time as a symptom")
            print(line)
    shown = np.unique(np.rint(np.linspace(0, len(lag_units) - 1, 12)).astype(int))
    print("vector autocorrelation of the simulated pair, lag in time units: " + " ".join(f"{lag_units[i]:.0f}:{acf[i]:.3f}" for i in shown))
    for entry in report["shape_fits"]:
        head = f"[shape of the vector MSD; {entry['condition']}"
        if "group" in entry:
            loss = dict(zip(entry["lag_s"], entry["measured_one_minus_acf"]))
            head += (f" = {entry['group']}; {entry['axes']}; {entry['window_s'][0]:g} to {entry['window_s'][1]:g} s; error {entry['error_assumed']}] "
                     + (f"length {entry['length_nm']:.2f} nm; " if "length_nm" in entry else "")
                     + "measured 1-C at 30/300/1800 s " + "/".join(f"{loss[t]:.3f}" if t in loss else "n/a" for t in (30.0, 300.0, 1800.0)) + ";")
        else:
            head += "]"
        if "time_s" in entry:
            low, high = entry["time_s_within_0p01_log_rmse"]
            boot = entry.get("bootstrap_segments_time_s")
            print(f"{head} time {1000 * entry['time_s']:.3f} ms per unit (almost as good: {1000 * low:.2f} to {1000 * high:.2f}); log RMSE {entry['log_rmse']:.3f}; "
                  f"slope sim/exp {entry['simulation_slope']:.3f}/{entry['experimental_slope']:.3f}; boundary {entry['boundary_optimum']}"
                  + (f"; 95% over chain segments {1000 * boot[0]:.2f}-{1000 * boot[2]:.2f} ms" if boot else ""))
            if entry.get("error_assumed") == "free":
                near = entry["almost_as_good"]
                print(f"    in-plane error fitted: {entry['error_mean_square_um2']:.4f} um2 ({1000 * math.sqrt(entry['error_mean_square_um2'] / 2):.0f} nm per axis)"
                      f"{' AT THE EDGE of the scan' if entry['error_at_edge_of_scan'] else ''}; almost as good: error "
                      f"{near['error_mean_square_um2'][0]:.4f} to {near['error_mean_square_um2'][1]:.4f} um2, time {1000 * near['time_s'][0]:.2f} to "
                      f"{1000 * near['time_s'][1]:.2f} ms, length {near['length_nm'][0]:.2f} to {near['length_nm'][1]:.2f} nm; lags fitted {entry['lags_fitted']}")
        else:
            print(f"{head} no time: {entry.get('time_error', entry.get('skipped'))}")
    print("PRELIMINARY unless the sampling check at this separation says otherwise.")
    print(os.path.join(args.out, "clock-150k-report.json"))
    return report


if __name__ == "__main__":
    main()
