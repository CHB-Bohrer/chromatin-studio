"""How the measured 150 kb distance of Mach et al. 2022 varies: between cells, within a track, and in time.

    python tools/calibration/mach2022/analyze_tracks.py --zip FOLDER/Mach_et_al_NG_2022.zip --out FOLDER

Reads the two-colour tables of the deposit (doi:10.5281/zenodo.6627715, folder ``two_colors``) one
file at a time, straight from the zip. Each row is the vector between the two labels in one frame
(columns x, y, z, frame, uniqueid; micrometres; one frame every 30 s by the paper). Files are grouped
by clone and by minutes of dTAG treatment, both read from the file name.

For each group it reports, with nothing fitted:

* the mean and mean-square distance, per axis as well, and which condition of the published summary
  (``references/mach2022/``) the group reproduces, by frame count and mean distance;
* the variance of the distance split exactly into a part within tracks and a part between tracks;
* how far the distance distribution is from that of a Gaussian vector (pooled and within tracks);
* the mean-square distance by half hour of the movie (bleaching or drift would show here);
* the mean-square change of the VECTOR against lag, and of the distance (radial), pooled over all
  pairs of frames and as a mean over tracks. Frames that are missing in a track stay missing: a lag
  is counted between two frames that were both measured.

The vector curve is the one a polymer model can be compared with by shape alone:
``MSD_vector(lag) = 2 <R^2> (1 - C(lag)) + 2 <e^2>``, with C the autocorrelation of the vector and e
the localization error, whatever the distribution of the distance. ``analyze_150k.py
--tracks-report`` makes that comparison with the simulated chain.

This is a description of published data, not a result of the model. numpy only; under 200 MB.
"""
import argparse
import csv
import io
import json
import math
import os
import re
import sys
import warnings
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_REFERENCE = os.path.join(HERE, "..", "..", "..", "references", "mach2022", "mach2022-150kb-summary.json")
NAME = re.compile(r"(\d{8})_two_colou?rs?_([0-9A-Za-z]+)_(\d+)min_(\d+)_")
GAUSSIAN_RATIO = 8.0 / (3.0 * math.pi)              # <d>^2 / <d^2> of a three-dimensional Gaussian vector
SHOWN = (1, 2, 3, 4, 5, 7, 10, 14, 20, 30, 40, 50, 60, 66)


def read_table(archive, info):
    """Tracks of one file: {track id: (frames, vectors)}; frames whole numbers, vectors in micrometres."""
    with archive.open(info) as raw:
        reader = csv.reader(io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline=""))
        header = [h.strip() for h in next(reader)]
        column = {name: header.index(name) for name in ("x", "y", "z", "frame")}
        ids = [header.index(name) for name in (("uniqueid",) if "uniqueid" in header else ("cell", "track")) if name in header]
        sigma = [header.index(name) for name in ("sigma_x", "sigma_y", "sigma_z", "sigma_d") if name in header]
        rows, sigmas, bad = {}, [], 0
        for row in reader:
            try:
                values = (int(round(float(row[column["frame"]]))), float(row[column["x"]]), float(row[column["y"]]), float(row[column["z"]]))
            except (ValueError, IndexError):
                bad += 1
                continue
            if not all(math.isfinite(v) for v in values[1:]):
                bad += 1
                continue
            rows.setdefault("|".join(row[i] for i in ids), []).append(values)
            if len(sigma) == 4:
                try:
                    sigmas.append([float(row[i]) for i in sigma])
                except ValueError:
                    pass
    tracks, repeats = {}, 0
    for key, values in rows.items():
        table = np.array(sorted(values), dtype=float)
        keep = np.concatenate([[True], np.diff(table[:, 0]) > 0])
        repeats += int((~keep).sum())
        tracks[key] = (table[keep, 0].astype(int), table[keep, 1:])
    return tracks, (np.mean(sigmas, axis=0).tolist() if sigmas else None), bad, repeats


class Group:
    """Running sums for the files of one clone and treatment time."""

    def __init__(self, lags, bin_frames):
        self.lags, self.bin_frames = lags, bin_frames
        self.files, self.dates, self.bad, self.repeats = 0, set(), 0, 0
        self.vector_sum, self.radial_sum, self.pairs = np.zeros((lags, 3)), np.zeros(lags), np.zeros(lags)
        self.track_vector, self.track_radial = [], []                   # per track, NaN where it has too few pairs at a lag
        self.tracks = []                                                # (points, span, mean d, mean square, var d, mean vector, square per axis)
        self.power4, self.power2 = np.zeros(3), np.zeros(3)             # pooled, about zero
        self.standard4, self.standard_n = 0.0, 0                        # components divided by their track's root mean square
        self.bins = {}
        self.sigmas = []

    def add_track(self, frames, vectors, first_frame, min_pairs, min_points):
        distance = np.sqrt(np.sum(vectors ** 2, axis=1))
        span = int(frames[-1] - frames[0] + 1)
        dense, dense_d = np.full((span, 3), np.nan), np.full(span, np.nan)
        dense[frames - frames[0]], dense_d[frames - frames[0]] = vectors, distance
        own_vector, own_radial = np.full(self.lags, np.nan), np.full(self.lags, np.nan)
        for k in range(1, min(self.lags, span - 1) + 1):
            step, step_d = dense[k:] - dense[:-k], dense_d[k:] - dense_d[:-k]
            valid = np.isfinite(step_d)
            n = int(valid.sum())
            if n:
                squares = np.sum(step[valid] ** 2, axis=0)
                radial = float(np.sum(step_d[valid] ** 2))
                self.vector_sum[k - 1] += squares
                self.radial_sum[k - 1] += radial
                self.pairs[k - 1] += n
                if n >= min_pairs:
                    own_vector[k - 1], own_radial[k - 1] = squares.sum() / n, radial / n
        self.track_vector.append(own_vector)
        self.track_radial.append(own_radial)
        self.tracks.append((len(frames), span, float(distance.mean()), float(np.mean(distance ** 2)), float(distance.var()),
                            vectors.mean(axis=0), np.mean(vectors ** 2, axis=0)))
        self.power2 += np.sum(vectors ** 2, axis=0)
        self.power4 += np.sum(vectors ** 4, axis=0)
        if len(frames) >= min_points:
            scaled = vectors / np.sqrt(np.mean(vectors ** 2, axis=0))
            self.standard4 += float(np.sum(scaled ** 4))
            self.standard_n += scaled.size
        for b, d2 in zip((frames - first_frame) // self.bin_frames, distance ** 2):
            total, count = self.bins.get(int(b), (0.0, 0))
            self.bins[int(b)] = (total + float(d2), count + 1)

    def summary(self, interval):
        points = np.array([t[0] for t in self.tracks], dtype=float)
        mean_d, square, variance = (np.array([t[i] for t in self.tracks]) for i in (2, 3, 4))
        n = points.sum()
        mean = float(np.sum(points * mean_d) / n)
        mean_square = float(np.sum(points * square) / n)
        within = float(np.sum(points * variance) / n)
        between = float(np.sum(points * (mean_d - mean) ** 2) / n)
        axes = np.sum(points[:, None] * np.array([t[6] for t in self.tracks]), axis=0) / n
        offsets = np.sqrt(np.sum(np.array([t[5] for t in self.tracks]) ** 2, axis=1))
        long = points >= 20
        with np.errstate(invalid="ignore", divide="ignore"):
            pooled_vector = self.vector_sum.sum(axis=1) / self.pairs
            pooled_axes = self.vector_sum / self.pairs[:, None]
            pooled_radial = self.radial_sum / self.pairs
        per_track_vector, per_track_radial = np.array(self.track_vector), np.array(self.track_radial)
        counted = np.sum(np.isfinite(per_track_radial), axis=0)

        def over_tracks(table):
            with warnings.catch_warnings():                              # a lag that no track reaches gives an empty mean
                warnings.simplefilter("ignore", RuntimeWarning)
                return np.nanmean(table, axis=0), np.nanstd(table, axis=0, ddof=1) / np.sqrt(np.maximum(counted, 1))

        vector_mean, vector_sem = over_tracks(per_track_vector)
        radial_mean, radial_sem = over_tracks(per_track_radial)
        clean = lambda values: [None if not np.isfinite(v) else float(v) for v in values]      # noqa: E731
        return {"files": self.files, "dates": sorted(self.dates), "tracks": len(self.tracks), "frames": int(n),
                "rows_skipped": self.bad, "repeated_frames_dropped": self.repeats,
                "track_points_quantiles_10_50_90": [float(q) for q in np.percentile(points, (10, 50, 90))],
                "track_span_frames_quantiles_10_50_90": [float(q) for q in np.percentile([t[1] for t in self.tracks], (10, 50, 90))],
                "mean_um": mean, "mean_square_um2": mean_square, "mean_square_by_axis_um2": [float(v) for v in axes],
                "twice_variance_um2": 2 * (mean_square - mean ** 2), "twice_variance_within_tracks_um2": 2 * within,
                "twice_variance_between_tracks_um2": 2 * between,
                "mean_squared_over_mean_square": mean ** 2 / mean_square, "gaussian_vector_would_give": GAUSSIAN_RATIO,
                "median_over_tracks_of_mean_squared_over_mean_square": float(np.median(mean_d[long] ** 2 / square[long])) if long.any() else None,
                "kurtosis_of_components_pooled": [float(v) for v in self.power4 * n / self.power2 ** 2],
                "kurtosis_of_components_within_tracks": self.standard4 / self.standard_n if self.standard_n else None,
                "track_mean_square_quantiles_10_50_90_um2": [float(q) for q in np.percentile(square[long], (10, 50, 90))] if long.any() else None,
                "track_mean_vector_length_median_um": float(np.median(offsets[long])) if long.any() else None,
                "mean_square_by_time_bin_um2": [self.bins[b][0] / self.bins[b][1] for b in sorted(self.bins)],
                "frames_by_time_bin": [self.bins[b][1] for b in sorted(self.bins)],
                "time_bin_s": self.bin_frames * interval,
                "mean_sigma_x_y_z_d_um": np.mean(self.sigmas, axis=0).tolist() if self.sigmas else None,
                "lag_s": [float((k + 1) * interval) for k in range(self.lags)], "pairs": [int(v) for v in self.pairs],
                "vector_msd_um2": clean(pooled_vector), "vector_msd_by_axis_um2": [clean(row) for row in pooled_axes.T],
                "radial_msd_um2": clean(pooled_radial),
                "tracks_counted": [int(v) for v in counted],
                "vector_msd_mean_over_tracks_um2": clean(vector_mean), "vector_msd_sem_over_tracks_um2": clean(vector_sem),
                "radial_msd_mean_over_tracks_um2": clean(radial_mean), "radial_msd_sem_over_tracks_um2": clean(radial_sem)}


def match_conditions(groups, reference):
    """Which group reproduces which condition of the published summary: frame count within 10%, mean distance within 3%."""
    wanted = {name: (row["n_frames"], row["mean_um"]) for name, row in reference.get("distance_by_condition", {}).items()}
    control = reference.get("control_same_locus", {})
    if control.get("n") and control.get("mean_um"):
        wanted["control"] = (control["n"], control["mean_um"])
    matched = {}
    for name, (frames, mean) in wanted.items():
        scores = {key: abs(g["frames"] / frames - 1) + abs(g["mean_um"] / mean - 1) for key, g in groups.items()
                  if abs(g["frames"] / frames - 1) <= 0.10 and abs(g["mean_um"] / mean - 1) <= 0.03}
        if scores:
            matched[name] = min(scores, key=scores.get)
    return matched


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--zip", required=True, help="Mach_et_al_NG_2022.zip (see inspect_tracks.py)")
    parser.add_argument("--out", required=True, help="output folder (outside the repository)")
    parser.add_argument("--reference", default=DEFAULT_REFERENCE, help="summary of the published source data")
    parser.add_argument("--folder", default="two_colors", help="folder of the archive that holds the two-colour tables")
    parser.add_argument("--interval", type=float, default=30.0, help="seconds between frames (30 s in the paper)")
    parser.add_argument("--lags", type=int, default=66, help="longest lag in frames (the published curves reach 66)")
    parser.add_argument("--min-pairs", type=int, default=10, help="pairs of frames a track needs at a lag to enter the mean over tracks")
    parser.add_argument("--min-points", type=int, default=20, help="frames a track needs for the per-track shape measures")
    parser.add_argument("--bin-frames", type=int, default=60, help="frames per time bin of the movie (60 = half an hour)")
    args = parser.parse_args(argv)
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    with open(args.reference, encoding="utf-8") as handle:
        reference = json.load(handle)

    groups, unnamed = {}, []
    with zipfile.ZipFile(args.zip) as archive:
        members = sorted((i for i in archive.infolist() if not i.is_dir() and f"/{args.folder}/" in "/" + i.filename
                          and i.filename.lower().endswith(".csv")), key=lambda i: i.filename)
        if not members:
            raise SystemExit(f"no .csv under {args.folder}/ in {args.zip}")
        for info in members:
            found = NAME.search(os.path.basename(info.filename))
            if not found:
                unnamed.append(info.filename)
                continue
            date, clone, minutes, _ = found.groups()
            tracks, sigma, bad, repeats = read_table(archive, info)
            group = groups.setdefault(f"{clone}_{int(minutes)}min", Group(args.lags, args.bin_frames))
            group.files, group.bad, group.repeats = group.files + 1, group.bad + bad, group.repeats + repeats
            group.dates.add(date)
            if sigma:
                group.sigmas.append(sigma)
            if tracks:
                first = min(int(frames[0]) for frames, _ in tracks.values())
                for frames, vectors in tracks.values():
                    group.add_track(frames, vectors, first, args.min_pairs, args.min_points)

    summaries = {key: group.summary(args.interval) for key, group in sorted(groups.items()) if group.tracks}
    conditions = match_conditions(summaries, reference)
    report = {"what": "variation of the two-colour distance in the deposited tracks of Mach et al. 2022; a description of published data, nothing fitted",
              "source": "doi:10.5281/zenodo.6627715, folder " + args.folder, "interval_s": args.interval, "files_read": len(members) - len(unnamed),
              "files_with_other_names": unnamed, "min_pairs": args.min_pairs, "min_points": args.min_points,
              "conditions": conditions, "groups": summaries}
    os.makedirs(args.out, exist_ok=True)
    out = os.path.join(args.out, "tracks-150kb-report.json")
    with open(out, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=1)

    named = {group: name for name, group in conditions.items()}
    print(f"{report['files_read']} files in {len(summaries)} groups (clone and minutes of treatment); {len(unnamed)} files with other names left out")
    shown = [k for k in SHOWN if k <= args.lags]
    row = lambda values: " ".join("   n/a" if values[k - 1] is None else f"{values[k - 1]:.4f}" for k in shown)      # noqa: E731
    for key, g in summaries.items():
        published = ""
        if key in named:
            ref = reference["control_same_locus"] if named[key] == "control" else reference["distance_by_condition"][named[key]]
            published = f" = published {named[key]} ({ref.get('n_frames', ref.get('n')):,} frames, mean {ref['mean_um']:.4f})"
        low, mid, high = g["track_points_quantiles_10_50_90"]
        print(f"[{key}]{published}: {g['files']} files, {g['tracks']} tracks, {g['frames']:,} frames; frames per track {mid:.0f} ({low:.0f} to {high:.0f})")
        print(f"  distance: mean {g['mean_um']:.4f} um, mean square {g['mean_square_um2']:.4f} um2 (x {g['mean_square_by_axis_um2'][0]:.4f}, "
              f"y {g['mean_square_by_axis_um2'][1]:.4f}, z {g['mean_square_by_axis_um2'][2]:.4f})")
        print(f"  2 Var(d) = {g['twice_variance_um2']:.4f} um2 = within tracks {g['twice_variance_within_tracks_um2']:.4f} + between tracks {g['twice_variance_between_tracks_um2']:.4f}")
        per_track = g["median_over_tracks_of_mean_squared_over_mean_square"]
        within = g["kurtosis_of_components_within_tracks"]
        print(f"  shape: mean^2/mean square {g['mean_squared_over_mean_square']:.3f} pooled, {'n/a' if per_track is None else format(per_track, '.3f')} median per track "
              f"(Gaussian vector {GAUSSIAN_RATIO:.3f}); kurtosis of components {np.mean(g['kurtosis_of_components_pooled']):.2f} pooled, "
              f"{'n/a' if within is None else format(within, '.2f')} within tracks (Gaussian 3)")
        print("  mean square by half hour of the movie: " + " ".join(f"{v:.4f}" for v in g["mean_square_by_time_bin_um2"]))
        print("  lag (s):                     " + " ".join(f"{k * args.interval:6.0f}" for k in shown))
        print("  vector MSD, pooled:          " + row(g["vector_msd_um2"]))
        print("  radial MSD, pooled:          " + row(g["radial_msd_um2"]))
        print("  radial MSD, mean over tracks: " + row(g["radial_msd_mean_over_tracks_um2"]))
    missing = [name for name in list(reference.get("distance_by_condition", {})) + ["control"] if name not in conditions]
    if missing:
        print("no group reproduces the published " + ", ".join(missing) + " (frame count within 10% and mean distance within 3%)")
    print("A description of published data; nothing is fitted here.")
    print(out)
    return report


if __name__ == "__main__":
    main()
