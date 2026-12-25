"""The Sox2 locus in mouse ES cells at 1 kb: model against Micro-C and live imaging.

Model: ``loci.sox2_locus_config`` (mm10 chr3:33.65-35.65 Mb, 2,000 beads, the
Sox2 start at bead 1000). Polymer and extrusion are the Jusuf 2026 baseline;
CTCF sites and their directions come from ChIP-seq peaks and motif strand
(``references/sox2/locus.json``). Nothing in the model is fitted to the data
it is compared with here, so every experimental check is a prediction.

Compared with:

1. Micro-C (Hsieh et al. 2020): the decay of contact frequency with genomic
   separation, the distance-normalized map, insulation, and the enrichment of
   the Sox2 promoter - SCR contact. Micro-C gives relative frequencies, so
   only shapes and ratios are compared, never absolute probabilities.
2. Live imaging of labelled pairs (Alexander et al. 2019, per-frame tracks in
   ``references/sox2/alexander2019_tracking.json``; Platania et al. 2024), in
   nanometres and seconds through the 1 kb clock (``core.KB1_CLOCK``, needs
   review). Alexander's labels sit about 250 nm apart even when only 14 kb of
   DNA separates them (their line with 1-112 kb deleted), so their distances
   are compared as mean squares above that line: what the genomic separation
   adds. The same subtraction gives the two-point relaxation in time.

Cases: ``extrusion`` (cohesin and CTCF) and ``bare`` (neither). A third case,
``extrusion_ep`` (plus a 3 kT well between the promoter and the SCR elements),
is defined but in no scale: it costs about eight times more per step. Add it
with ``--set cases=...`` when wanted.

Limits that bear on the reading: one 2 Mb chain in its own sphere is confined
beyond about 100 kb (docs/JUSUF2026.md); the contact radius of Micro-C is not
known, so three radii are reported; only the ``dynamics`` scale runs extrusion
at the clock's own speed (``pilot`` 16 times and ``standard`` 4 times faster,
processivity unchanged). dt 0.01 gives the same chain statistics as the
baseline's 0.004 (docs/SOX2_LOCUS.md).
"""

import csv
import json
import math
import time
import warnings

import numpy as np
from scipy.spatial import cKDTree

from ..engine import Simulation
from ..loci import REFERENCES, bead_of, sox2_annotation, sox2_locus_config, sphere_radius
from .core import (EXPERIMENTAL, KB1_CLOCK, NUMERICAL, band, check, figure, mean_sem, series, source,
                   validated)

REFERENCE = REFERENCES / "sox2"
HIST_WIDTH, HIST_BINS = 0.25, 320            # distance histograms: 0.25 bead units up to 80
R2_SEPARATIONS = [1, 2, 5, 10, 20, 50, 100, 125, 200, 500]
MSD_LAGS = [1, 2, 3, 5, 8, 12, 20, 30, 50, 80, 120, 200, 300, 500, 800, 1200, 2000, 3000, 5000]   # in samples
# Alexander 2019 cell line that each model pair is compared with.
ALEXANDER_LINES = {"alexander_sox2_scr": "Sox2-SCR_ESC", "alexander_control": "Control-Control_ESC",
                   "alexander_scr_control": "SCR-Control_ESC"}
PAIRS = {                                     # imaging label pairs (keys of locus.json imaging_labels)
    "alexander_sox2_scr": ("alexander2019_sox2", "alexander2019_scr"),
    "alexander_control": ("alexander2019_control_a", "alexander2019_control_b"),
    "alexander_scr_control": ("alexander2019_scr", "alexander2019_scr_control_b"),
    "alexander_short": ("alexander2019_sox2", "alexander2019_sox2_plus_14kb"),
    "platania_sox2_scr": ("platania2024_promoter", "platania2024_scr"),
}

STUDY = {
    "id": "sox2_locus",
    "title": "Sox2 locus in mouse ES cells at 1 kb: contacts and distances",
    "components": ["chromatin mechanics", "cohesin extrusion", "CTCF capture from ChIP-seq peaks",
                   "optional enhancer-promoter attraction"],
    "question": "Without fitting anything to this locus, how close does the 1 kb baseline come to the measured "
                "contact map and to the measured Sox2 - enhancer distance?",
    "evidence": [EXPERIMENTAL, NUMERICAL],
    "sources": [
        source("Hsieh et al. (2020) Mol. Cell 78:539", "https://doi.org/10.1016/j.molcel.2020.03.002",
               "Micro-C contact map of mouse ES cells (4DN file 4DNFINNZDDXV, 1 kb bins, mm10)."),
        source("Alexander et al. (2019) eLife 8:e41769", "https://doi.org/10.7554/eLife.41769",
               "Per-frame 3D positions of label pairs (20 s frames): Sox2-SCR, two control pairs, and a line "
               "with 1-112 kb deleted. Mean 3D distance 339 nm for Sox2-SCR and 253 nm with the deletion."),
        source("Platania et al. (2024) Sci. Adv. 10:eadq0987", "https://doi.org/10.1126/sciadv.adq0987",
               "Median 2D distance of 164 nm (live) and 160 nm (fixed) between labels at the Sox2 promoter "
               "and inside the SCR."),
        source("ENCODE Project, experiments ENCSR362VNF and ENCSR000CCB", "https://www.encodeproject.org/",
               "CTCF ChIP-seq peaks in mouse ES cells (positions and signal of the model's barriers).",
               used_as="model input"),
        source("Jusuf et al. (2026) Nat. Struct. Mol. Biol.", "https://doi.org/10.1038/s41594-026-01819-2",
               "Polymer and extrusion parameters of the baseline; 550 bp/s per motor subunit.",
               used_as="model input"),
    ],
    "scales": {
        "smoke": {"dt": 0.01, "run_units": 40.0, "burn_in_fraction": 0.25, "sample_units": 4.0,
                  "time_compression": 400.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                  "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 200,
                  "cases": ["extrusion", "bare"], "replicas": 1, "seed": 3405},
        # Exploratory: fits a cloud session. Extrusion and unloading run 16 times
        # faster than the 1 kb clock allows (processivity unchanged) and dt is
        # 0.01, the engine's upper limit, instead of the baseline's 0.004.
        "pilot": {"dt": 0.01, "run_units": 10000.0, "burn_in_fraction": 0.25, "sample_units": 4.0,
                  "time_compression": 16.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                  "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 250,
                  "cases": ["extrusion", "bare"], "replicas": 4, "seed": 3405},
        # Contact map and distances. Extrusion and unloading run 4 times faster than
        # the clock allows, so a replica spans three cohesin residences while a
        # 150 kb loop still relaxes about twice per residence. Bare-chain dynamics
        # are unaffected by the compression and give the relaxation check.
        "standard": {"dt": 0.01, "run_units": 60000.0, "burn_in_fraction": 0.1, "sample_units": 10.0,
                     "time_compression": 4.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                     "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 250,
                     "cases": ["extrusion", "bare"], "replicas": 8, "seed": 3405},
        # Physical ratio of extrusion to polymer motion (550 bp/s per leg, 273 s
        # residence at 3.40 ms per unit) at the baseline time step: relaxation
        # with extrusion. One replica is 340 s, about 1.2 residences, so its
        # contact map is noisy; use ``standard`` for the map.
        "dynamics": {"dt": 0.004, "run_units": 100000.0, "burn_in_fraction": 0.1, "sample_units": 20.0,
                     "time_compression": 1.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                     "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 250,
                     "cases": ["extrusion", "bare"], "replicas": 6, "seed": 3405},
    },
}

CASES = {"extrusion": {"extrusion": True, "ep": False}, "bare": {"extrusion": False, "ep": False},
         "extrusion_ep": {"extrusion": True, "ep": True}}


def cases(params):
    return [{"id": name, **CASES[name]} for name in params["cases"]]


def build_config(params, case, seed):
    config = sox2_locus_config(extrusion=case["extrusion"], ep_attraction=case["ep"],
                               seconds_per_unit=KB1_CLOCK["time_s_per_unit"],
                               time_compression=params["time_compression"],
                               max_capture=params["ctcf_max_capture"], half_signal=params["ctcf_half_signal"],
                               flank_kb=params.get("flank_kb", 0))
    config["simulation"]["dt"] = params["dt"]
    config["seed"] = int(seed)
    return validated(config)


def _label_beads(annotation):
    labels = annotation["imaging_labels"]
    return {name: (bead_of(annotation, labels[a]), bead_of(annotation, labels[b]))
            for name, (a, b) in PAIRS.items() if a in labels and b in labels}


def simulate(params, case, seed, save_partial):
    annotation = sox2_annotation()
    sim = Simulation(build_config(params, case, seed))
    # With flanks the chain is longer than the annotated window; everything below is measured on the window.
    flank = int(params.get("flank_kb", 0))
    n = sim.n_chromatin - 2 * flank
    if case["extrusion"]:
        # 1D steady state of the extruders before mechanics (positions do not enter).
        rate, off = sim.cohesin_config["step_rate"], sim.cohesin_config["off_rate"]
        for _ in range(int(3.0 / off / (0.5 / rate))):
            sim._advance_cohesin(0.5 / rate)
    cutoffs = [float(c) for c in params["cutoffs"]]
    map_index = cutoffs.index(float(params["map_cutoff"]))
    block = int(params["map_bin"])
    nb = n // block
    labels = _label_beads(annotation)
    promoter = bead_of(annotation, next(e for e in annotation["elements"] if e["id"] == "Sox2")["start"])
    every = max(1, int(round(params["sample_units"] / sim.dt)))
    total = int(params["run_units"] / sim.dt)
    burn = (int(total * params["burn_in_fraction"]) // every) * every
    ps = np.zeros((len(cutoffs), n), dtype=np.int64)
    coarse = np.zeros(nb * nb, dtype=np.int64)
    view = np.zeros((len(cutoffs), n), dtype=np.int64)
    r2 = np.zeros(len(R2_SEPARATIONS))
    hist3 = {name: np.zeros(HIST_BINS, dtype=np.int64) for name in labels}
    hist2 = {name: np.zeros(HIST_BINS, dtype=np.int64) for name in labels}
    loop_sum, loop_count, samples = 0.0, 0, 0
    tracks = {name: [] for name in labels}        # separation vector of each pair at every sample

    def two_point_msd():
        """Mean squared change of each pair's separation vector at lags of whole samples."""
        lags = [lag for lag in MSD_LAGS if lag < samples]
        record = {"lag_units": [lag * every * sim.dt for lag in lags], "pairs": {}}
        for name, vectors in tracks.items():
            v = np.asarray(vectors)
            record["pairs"][name] = {
                "sum": [float(np.sum((v[lag:] - v[:-lag]) ** 2)) for lag in lags], "count": [len(v) - lag for lag in lags]}
        return record

    def observables():
        return {"beads": n, "chain_beads": int(sim.n_chromatin), "dt": sim.dt, "cutoffs": cutoffs, "map_cutoff": cutoffs[map_index], "map_bin": block,
                "samples": samples, "steps_done": int(sim.step_count), "time_done": float(sim.time),
                "ps": ps.tolist(), "coarse_map": coarse.tolist(), "promoter": promoter, "view": view.tolist(),
                "r2_separations": R2_SEPARATIONS, "r2_sum": r2.tolist(), "labels": {k: list(v) for k, v in labels.items()},
                "hist_width": HIST_WIDTH, "hist3": {k: v.tolist() for k, v in hist3.items()},
                "hist2": {k: v.tolist() for k, v in hist2.items()},
                "mean_loop_kb": loop_sum / loop_count if loop_count else None,
                "cohesin": dict(sim.cohesin_config) if case["extrusion"] else None,
                "barriers": len(sim.barriers), "seconds_per_step": seconds_per_step, "msd": two_point_msd()}

    seconds_per_step = None
    clock = time.perf_counter()
    sim.step(burn)
    for index in range((total - burn) // every):
        sim.step(every)
        x = sim.positions[flank:flank + n]
        pairs = cKDTree(x).query_pairs(max(cutoffs), output_type="ndarray")
        i, j = pairs[:, 0], pairs[:, 1]
        d2 = np.sum((x[i] - x[j]) ** 2, axis=1)
        for k, cutoff in enumerate(cutoffs):
            near = d2 < cutoff * cutoff
            ps[k] += np.bincount(j[near] - i[near], minlength=n)
            if k == map_index:
                keep = near & (i < nb * block) & (j < nb * block)
                coarse += np.bincount((i[keep] // block) * nb + j[keep] // block, minlength=nb * nb)
            view[k] += np.sum((x - x[promoter]) ** 2, axis=1) < cutoff * cutoff
        for k, s in enumerate(R2_SEPARATIONS):
            r2[k] += float(np.mean(np.sum((x[s:] - x[:-s]) ** 2, axis=1)))
        for name, (a, b) in labels.items():
            delta = x[a] - x[b]
            hist3[name][min(HIST_BINS - 1, int(math.sqrt(float(delta @ delta)) / HIST_WIDTH))] += 1
            hist2[name][min(HIST_BINS - 1, int(math.hypot(delta[0], delta[1]) / HIST_WIDTH))] += 1
            tracks[name].append(delta.copy())
        for left, right in sim.cohesin:               # every extruder of the chain, flanks included
            loop_sum += right - left
            loop_count += 1
        samples += 1
        seconds_per_step = (time.perf_counter() - clock) / max(1, sim.step_count)
        if (index + 1) % int(params["partial_every"]) == 0:
            save_partial(observables())
    return observables()


# --- reference data -------------------------------------------------------

def _nanmean(values, axis=None):
    """Mean over finite entries; NaN (without a warning) where there are none."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(values, axis=axis)


def _microc():
    """Balanced Micro-C of the window (dense, NaN where a bin has no weight) and P(s)."""
    data = np.load(REFERENCE / "microc_window_1kb.npz")
    weight = data["weight"]
    n = weight.size
    matrix = np.zeros((n, n))
    i, j = data["i"].astype(int), data["j"].astype(int)
    matrix[i, j] = data["count"] * weight[i] * weight[j]
    matrix = matrix + np.triu(matrix, 1).T
    valid = np.isfinite(weight)
    matrix[~valid, :] = np.nan
    matrix[:, ~valid] = np.nan
    with (REFERENCE / "microc_ps_1kb.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    ps = np.array([float(r["balanced_frequency"]) if r["balanced_frequency"] else np.nan for r in rows])
    return matrix, ps


def _coarsen(matrix, block):
    """Mean over the valid 1 kb pixels (separation >= 1) of each block x block cell."""
    nb = matrix.shape[0] // block
    m = matrix[:nb * block, :nb * block].copy()
    np.fill_diagonal(m, np.nan)
    cells = m.reshape(nb, block, nb, block)
    return _nanmean(cells, axis=(1, 3))


def _model_matrix(record):
    """Coarse contact probability per bead pair from one run's counts."""
    block, n = record["map_bin"], record["beads"]
    nb = n // block
    counts = np.asarray(record["coarse_map"], dtype=float).reshape(nb, nb)
    counts = counts + np.triu(counts, 1).T
    pairs = np.full((nb, nb), float(block * block))
    np.fill_diagonal(pairs, block * (block - 1) / 2)
    return counts / pairs / record["samples"]


def _expected(coarse):
    nb = coarse.shape[0]
    return np.array([_nanmean(np.diagonal(coarse, k)) for k in range(nb)])


def _log_ratio(coarse):
    expected = _expected(coarse)
    nb = coarse.shape[0]
    index = np.abs(np.subtract.outer(np.arange(nb), np.arange(nb)))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log2(coarse / expected[index])


def _insulation(coarse, width):
    nb = coarse.shape[0]
    values = np.full(nb, np.nan)
    for k in range(width, nb - width):
        square = coarse[k - width:k, k:k + width]
        if np.isfinite(square).mean() > 0.5:
            values[k] = _nanmean(square)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log2(values / _nanmean(values))


def _slope(separation, probability, low, high):
    keep = (separation >= low) & (separation <= high) & np.isfinite(probability) & (probability > 0)
    if keep.sum() < 3:
        return None
    return float(np.polyfit(np.log(separation[keep]), np.log(probability[keep]), 1)[0])


def _log_bins(low, high, count):
    edges = np.unique(np.round(np.geomspace(low, high, count + 1)).astype(int))
    return list(zip(edges[:-1], edges[1:]))


def _binned(curve, bins):
    return np.array([_nanmean(curve[a:b]) if b > a else np.nan for a, b in bins])


def _model_ps(record, k):
    n = record["beads"]
    counts = np.asarray(record["ps"][k], dtype=float)
    return counts / np.maximum(1, n - np.arange(n)) / record["samples"]


def _correlation(a, b, keep):
    keep = keep & np.isfinite(a) & np.isfinite(b)
    if keep.sum() < 10:
        return None, int(keep.sum())
    return float(np.corrcoef(a[keep], b[keep])[0, 1]), int(keep.sum())


def _distance_statistics(histogram, width):
    counts = np.asarray(histogram, dtype=float)
    centers = (np.arange(counts.size) + 0.5) * width
    total = counts.sum()
    mean = float((counts * centers).sum() / total)
    cumulative = np.cumsum(counts) / total
    k = int(np.searchsorted(cumulative, 0.5))
    below = cumulative[k - 1] if k else 0.0
    median = float((k + (0.5 - below) / max(cumulative[k] - below, 1e-12)) * width)
    return mean, median


def _mean_square(histogram, width):
    counts = np.asarray(histogram, dtype=float)
    centers = (np.arange(counts.size) + 0.5) * width
    return float((counts * centers ** 2).sum() / counts.sum())


def _chain_r2(record, separation):
    """Chain-averaged <R^2> at a separation, interpolated on the recorded ones (log-log)."""
    seps = np.asarray(record["r2_separations"], dtype=float)
    r2 = np.asarray(record["r2_sum"], dtype=float) / record["samples"]
    return float(np.exp(np.interp(math.log(separation), np.log(seps), np.log(r2))))


def _floor_r2(record):
    """Mean square distance (units^2) of the 14 kb pair that stands in for the deletion line."""
    if "alexander_short" in record["hist3"]:
        return _mean_square(record["hist3"]["alexander_short"], record["hist_width"])
    return _chain_r2(record, 14)       # runs made before the pair was recorded


def _relaxation(record, pair):
    """Fraction of the pair's two-point plateau reached at each lag, above the 14 kb pair.

    (MSD_pair - MSD_short) / (2 (R2_pair - R2_short)): 0 at lag zero, 1 once the
    separation vector has lost its memory. Dimensionless, so it tests the clock's
    time and not its length.
    """
    msd = record.get("msd")
    if not msd or pair not in msd["pairs"] or "alexander_short" not in msd["pairs"] or not msd["lag_units"]:
        return None
    one, short = msd["pairs"][pair], msd["pairs"]["alexander_short"]
    width = record["hist_width"]
    plateau = 2.0 * (_mean_square(record["hist3"][pair], width) - _floor_r2(record))
    excess = np.asarray(one["sum"]) / np.asarray(one["count"]) - np.asarray(short["sum"]) / np.asarray(short["count"])
    return np.asarray(msd["lag_units"], dtype=float), excess / plateau


def _pool(results, case_id):
    return [r["observables"] for r in results if r["case"]["id"] == case_id and r["observables"].get("samples")]


def analyze(params, results):
    checks, findings, figures, summary = [], [], [], {}
    annotation = sox2_annotation()
    measured = json.loads((REFERENCE / "measurements.json").read_text(encoding="utf-8"))
    tracking = json.loads((REFERENCE / "alexander2019_tracking.json").read_text(encoding="utf-8"))
    microc, microc_ps = _microc()
    nm = KB1_CLOCK["length_nm_per_unit"]
    block = int(params["map_bin"])
    data_coarse = _coarsen(microc, block)
    data_ratio = _log_ratio(data_coarse)
    separation = np.arange(microc_ps.size, dtype=float)
    data_slopes = {"5-50": _slope(separation, microc_ps, 5, 50), "50-500": _slope(separation, microc_ps, 50, 500)}
    bins = _log_bins(2, 1000, 18)
    centers = [math.sqrt(a * (b - 1)) if b - 1 > a else float(a) for a, b in bins]
    reference_bin = int(np.argmin(np.abs(np.log(np.asarray(centers) / 10.0))))
    data_binned = _binned(microc_ps, bins)
    data_binned = data_binned / data_binned[reference_bin]
    summary["microc"] = {"slopes": data_slopes, "file": annotation["microc"]["file"]}
    summary["clock"] = KB1_CLOCK
    pooled = {name: _pool(results, name) for name in CASES}
    main = "extrusion" if pooled["extrusion"] else next((name for name in CASES if pooled[name]), None)
    if main is None:
        return {"checks": [], "findings": ["No finished run."], "figures": [], "summary": summary}
    cutoffs = pooled[main][0]["cutoffs"]
    k_main = cutoffs.index(pooled[main][0]["map_cutoff"])
    promoter = pooled[main][0]["promoter"]
    prediction = ("Prediction: no model parameter was fitted to this locus. ")
    ps_series = [series("Micro-C (Hsieh 2020), 10 Mb around Sox2", centers, data_binned.tolist(), role="experiment",
                        style="connected")]
    per_case = {}
    for name, records in pooled.items():
        if not records:
            continue
        entry = {"replicas": len(records), "samples": int(sum(r["samples"] for r in records)),
                 "seconds_per_step": records[0]["seconds_per_step"], "mean_loop_kb": records[0]["mean_loop_kb"]}
        slopes = {}
        for k, cutoff in enumerate(cutoffs):
            curves = [_model_ps(r, k) for r in records]
            slopes[str(cutoff)] = {
                key: mean_sem([s for s in (_slope(separation[:len(c)], c, *span) for c in curves) if s is not None])
                for key, span in (("5-50", (5, 50)), ("50-500", (50, 500)))}
        entry["ps_slopes"] = slopes
        curve = np.mean([_model_ps(r, k_main) for r in records], axis=0)
        binned = _binned(curve, bins)
        binned = binned / binned[reference_bin]
        with np.errstate(divide="ignore", invalid="ignore"):
            difference = np.log10(binned / data_binned)
        entry["ps_log10_rms_difference"] = float(np.sqrt(np.nanmean(difference[np.isfinite(difference)] ** 2)))
        entry["ps_relative_to_10kb"] = dict(zip([f"{c:.0f} kb" for c in centers], np.round(binned, 5).tolist()))
        seps = records[0]["r2_separations"]
        r2 = np.mean([np.asarray(r["r2_sum"]) / r["samples"] for r in records], axis=0)
        entry["r2_per_kb"] = dict(zip([str(s) for s in seps], np.round(r2 / np.asarray(seps), 3).tolist()))
        matrices = [_model_matrix(r) for r in records]
        coarse = np.mean(matrices, axis=0)
        entry["_coarse"], entry["_curve"] = coarse, curve
        half = len(matrices) // 2
        entry["_halves"] = (np.mean(matrices[:half], axis=0), np.mean(matrices[half:], axis=0)) if half else None
        distances = {}
        width = records[0]["hist_width"]
        floors = [_floor_r2(r) for r in records]
        for label in PAIRS:
            if label not in records[0]["hist3"]:
                continue
            per_replica = [_distance_statistics(r["hist3"][label], width) for r in records]
            per_replica_2d = [_distance_statistics(r["hist2"][label], width) for r in records]
            squares = [_mean_square(r["hist3"][label], width) for r in records]
            mean3, sem3 = mean_sem([m for m, _ in per_replica])
            median2, sem2 = mean_sem([m for _, m in per_replica_2d])
            square, square_sem = mean_sem(squares)
            excess, excess_sem = mean_sem([a - b for a, b in zip(squares, floors)])
            distances[label] = {"beads": records[0]["labels"][label], "mean_3d_nm": mean3 * nm,
                                "mean_3d_nm_sem": None if sem3 is None else sem3 * nm,
                                "median_2d_nm": median2 * nm, "median_2d_nm_sem": None if sem2 is None else sem2 * nm,
                                "mean_square_nm2": square * nm * nm,
                                "mean_square_nm2_sem": None if square_sem is None else square_sem * nm * nm,
                                "excess_mean_square_nm2": excess * nm * nm,
                                "excess_mean_square_nm2_sem": None if excess_sem is None else excess_sem * nm * nm}
        entry["floor_mean_square_nm2"] = float(np.mean(floors)) * nm * nm
        # The same quantity averaged over every pair of the window at that separation: far less
        # noisy than one pair, and blind to where the pair sits.
        average, average_sem = mean_sem([_chain_r2(r, 125) - _chain_r2(r, 14) for r in records])
        entry["window_average_added_by_111kb_nm2"] = average * nm * nm
        entry["window_average_added_by_111kb_nm2_sem"] = None if average_sem is None else average_sem * nm * nm
        entry["floor_from"] = ("the recorded 14 kb pair" if "alexander_short" in records[0]["hist3"]
                               else "the chain-averaged <R^2> at 14 kb (pair not recorded in these runs)")
        curves = [c for c in (_relaxation(r, "alexander_sox2_scr") for r in records) if c is not None]
        if curves:
            shortest = min(len(c[0]) for c in curves)
            fractions = np.array([c[1][:shortest] for c in curves])
            entry["_relaxation"] = (curves[0][0][:shortest] * KB1_CLOCK["time_s_per_unit"], fractions.mean(axis=0),
                                    fractions.std(axis=0, ddof=1) / math.sqrt(len(curves)) if len(curves) > 1 else None)
        entry["distances"] = distances
        per_case[name] = entry
        if name in ("extrusion", "bare"):
            ps_series.append(series({"extrusion": "Model, cohesin and CTCF", "bare": "Model, bare chain"}[name],
                                    centers, binned.tolist(), group=name, style="connected"))
    summary["cases"] = {name: {k: v for k, v in entry.items() if not k.startswith("_")} for name, entry in per_case.items()}
    figures.append(figure("contact_decay", "Contact frequency against genomic separation (1 at 10 kb)",
                          x_label="separation (kb)", y_label="contact frequency relative to 10 kb",
                          x_scale="log", y_scale="log", series=ps_series,
                          note=f"Model contact radius {cutoffs[k_main]:g} bead diameters "
                               f"({cutoffs[k_main] * nm:.0f} nm at the 1 kb clock). Micro-C is balanced with the "
                               "file's own weights. Both curves are divided by their value near 10 kb."))

    entry = per_case[main]
    main_label = {"extrusion": "cohesin and CTCF", "bare": "bare chain", "extrusion_ep": "cohesin, CTCF and E-P well"}[main]
    for key, span in (("5-50", "5-50 kb"), ("50-500", "50-500 kb")):
        value, sem = entry["ps_slopes"][str(cutoffs[k_main])][key]
        checks.append(check(f"decay_slope_{key.replace('-', '_')}kb", f"Contact decay exponent, {span} ({main_label})",
                            value, data_slopes[key], evidence=EXPERIMENTAL, sem=sem,
                            low=round(data_slopes[key] - 0.15, 3), high=round(data_slopes[key] + 0.15, 3), unit="log-log slope",
                            note=prediction + f"Window: the Micro-C exponent +/- 0.15. Contact radius "
                                              f"{cutoffs[k_main]:g}; other radii are in the summary."))
    checks.append(check("decay_shape", f"Contact decay 2 kb - 1 Mb against Micro-C ({main_label})",
                        entry["ps_log10_rms_difference"], 0.0, evidence=EXPERIMENTAL, low=0.0, high=0.15,
                        unit="rms log10 ratio", note=prediction + "Both curves set to 1 near 10 kb; 0.15 is a factor 1.4."))

    model_ratio = _log_ratio(entry["_coarse"])
    nb = model_ratio.shape[0]
    index = np.arange(nb)
    gap = np.abs(np.subtract.outer(index, index)) * block
    centre = promoter // block
    inside = (np.abs(index - centre) * block <= 500)
    region = np.logical_and.outer(inside, inside) & (gap >= 20) & (gap <= 500) & np.triu(np.ones((nb, nb), bool), 1)
    r_map, used = _correlation(model_ratio, data_ratio, region)
    checks.append(check("map_correlation", f"Distance-normalized map, 20-500 kb within 500 kb of Sox2 ({main_label})",
                        r_map, 1.0, evidence=EXPERIMENTAL, low=0.3, high=None, unit="Pearson r of log2(observed/expected)",
                        note=prediction + f"{block} kb cells, {used} cells with contacts in both maps."))
    width = max(2, 100 // block)
    ins_model, ins_data = _insulation(entry["_coarse"], width), _insulation(data_coarse, width)
    r_ins, _ = _correlation(ins_model, ins_data, inside)
    checks.append(check("insulation_correlation", f"Insulation profile within 500 kb of Sox2 ({main_label})",
                        r_ins, 1.0, evidence=EXPERIMENTAL, low=0.5, high=None, unit="Pearson r",
                        note=prediction + "Mean contact across each position between the 100 kb on either side."))
    if entry["_halves"]:
        # How well the model's own map repeats: one half of the replicas against the other.
        first, second = entry["_halves"]
        r_map_self, _ = _correlation(_log_ratio(first), _log_ratio(second), region)
        r_ins_self, _ = _correlation(_insulation(first, width), _insulation(second, width), inside)
        summary["map_reproducibility"] = {"replicas": entry["replicas"], "map_half_against_half": r_map_self,
                                          "insulation_half_against_half": r_ins_self}
        if r_map_self is not None and r_ins_self is not None:
            limited = [name for name, value, floor in (("map", r_map_self, 0.3), ("insulation profile", r_ins_self, 0.5))
                       if value < floor]
            findings.append("Model against itself (half of the replicas against the other half): r = {:.2f} for the "
                            "distance-normalized map and {:.2f} for the insulation profile.{}".format(
                                r_map_self, r_ins_self,
                                " That is below the pass mark of the {} check{}, so at this run length a failure "
                                "there says the run is too short, not that the model is wrong.".format(
                                    " and ".join(limited), "s" if len(limited) > 1 else "") if limited else ""))
    kb = (index - centre) * block
    figures.append(figure("insulation", "Insulation around Sox2", x_label="position relative to the Sox2 start (kb)",
                          y_label="log2 insulation (lower = stronger boundary)",
                          series=[series("Micro-C", kb[inside].tolist(), ins_data[inside].tolist(), role="experiment",
                                         style="line"),
                                  series(f"Model, {main_label}", kb[inside].tolist(), ins_model[inside].tolist(),
                                         group=main, style="line")],
                          note="The SCR lies 105-112 kb to the right of the Sox2 start."))

    # Sox2 promoter - SCR contact relative to the contact expected at that separation.
    scr = next(e for e in annotation["elements"] if e["id"] == "SCR")
    scr_beads = np.arange(bead_of(annotation, scr["start"]), bead_of(annotation, scr["end"] - 1) + 1)
    promoter_beads = np.arange(promoter - 1, promoter + 2)
    gaps = np.abs(np.subtract.outer(promoter_beads, scr_beads))
    data_pixels = microc[np.ix_(promoter_beads, scr_beads)]
    usable = np.isfinite(data_pixels)
    data_enrichment = float(np.nansum(data_pixels) / np.sum(microc_ps[gaps][usable]))
    enrichment = {"microc": data_enrichment}
    for name, case_entry in per_case.items():
        records = pooled[name]
        # The stored promoter view gives 1 kb contacts from the promoter bead only.
        views = np.mean([np.asarray(r["view"][k_main], dtype=float) / r["samples"] for r in records], axis=0)
        expected = case_entry["_curve"][np.abs(scr_beads - promoter)]
        enrichment[name] = float(views[scr_beads].sum() / expected.sum())
        each = [float((np.asarray(r["view"][k_main], dtype=float) / r["samples"])[scr_beads].sum() / expected.sum())
                for r in records]
        case_entry["enrichment_per_replica"] = each
        summary["cases"][name]["sox2_scr_enrichment_per_replica"] = each
    summary["sox2_scr_contact_enrichment"] = enrichment
    logs = [math.log2(value / data_enrichment) for value in per_case[main]["enrichment_per_replica"] if value > 0]
    enrichment_sem = mean_sem(logs)[1] if len(logs) > 1 else None
    checks.append(check("sox2_scr_enrichment", f"Sox2 promoter - SCR contact over expectation ({main_label})",
                        math.log2(enrichment[main] / data_enrichment) if enrichment[main] > 0 else None, 0.0,
                        evidence=EXPERIMENTAL, sem=enrichment_sem, low=-0.585, high=0.585, unit="log2(model / Micro-C)",
                        note=prediction + f"Micro-C enrichment {data_enrichment:.2f}, model {enrichment[main]:.2f} "
                                          "(pooled replicas; the standard error is over replicas); window: within a "
                                          "factor 1.5."))
    offsets = np.arange(-300, 301, block)
    view_series = []
    with np.errstate(divide="ignore", invalid="ignore"):
        data_row = np.array([data_ratio[centre, centre + o // block] for o in offsets])
        model_row = np.array([model_ratio[centre, centre + o // block] for o in offsets])
    far = np.abs(offsets) >= 15
    view_series.append(series("Micro-C", offsets[far].tolist(), data_row[far].tolist(), role="experiment", style="line"))
    view_series.append(series(f"Model, {main_label}", offsets[far].tolist(), model_row[far].tolist(), group=main,
                              style="line"))
    figures.append(figure("promoter_view", "Contacts of the Sox2 promoter relative to expectation",
                          x_label="position relative to the Sox2 start (kb)", y_label="log2(observed / expected)",
                          series=view_series, bands=[band("SCR", role="reference", x=(105, 112))],
                          note=f"{block} kb cells; expectation is the mean at the same separation in the same map."))

    # Distances in nanometres and relaxation in seconds.
    platania = measured["sox2_scr_live_distance_platania2024"]
    lines = tracking["lines"]
    d = entry["distances"]
    conditional = (f"Conditional on {nm} nm per bead ({KB1_CLOCK['status']}) and on one 2 Mb chain in its own sphere. ")
    floor_note = ("Both sides are mean square 3D distances above the pair that is 14 kb apart (Alexander's line with "
                  "1-112 kb deleted; in the model " + entry["floor_from"] + "). ")
    data = lines["Sox2-SCR_ESC"]
    checks.append(check("excess_distance_sox2_scr", f"Sox2 - SCR labels: mean square distance added by 111 kb ({main_label})",
                        d["alexander_sox2_scr"]["excess_mean_square_nm2"], data["excess_mean_square_nm2"],
                        evidence=EXPERIMENTAL, sem=d["alexander_sox2_scr"]["excess_mean_square_nm2_sem"],
                        low=round(data["excess_mean_square_nm2"] - 2 * data["excess_mean_square_nm2_sem"]),
                        high=round(data["excess_mean_square_nm2"] + 2 * data["excess_mean_square_nm2_sem"]), unit="nm^2",
                        note=prediction + conditional + floor_note + "Window: the measurement +/- 2 standard errors "
                             "(bootstrap over loci)."))
    data_ratio_control = lines["Control-Control_ESC"]["excess_mean_square_nm2"] / data["excess_mean_square_nm2"]
    ratio = d["alexander_control"]["excess_mean_square_nm2"] / d["alexander_sox2_scr"]["excess_mean_square_nm2"]
    checks.append(check("control_pair_farther", f"Control pair across the SCR boundary against Sox2 - SCR ({main_label})",
                        ratio, data_ratio_control, evidence=EXPERIMENTAL, low=1.0, high=None,
                        unit="ratio of added mean square distance",
                        note=prediction + floor_note + f"Measured ratio {data_ratio_control:.2f} for labels 43 kb and "
                             "164 kb beyond the Sox2 start against the Sox2 - SCR labels, at nearly the same genomic "
                             "separation. Only the direction (above 1) is required; the length scale cancels."))
    findings.append("Averaged over every pair of the window, 111 kb adds {:.0f} +/- {:.0f} thousand nm^2 of mean square "
                    "distance ({}); the three measured pairs add {:.0f}, {:.0f} and {:.0f} thousand.".format(
                        entry["window_average_added_by_111kb_nm2"] / 1000,
                        (entry["window_average_added_by_111kb_nm2_sem"] or 0) / 1000, main_label,
                        *(lines[ALEXANDER_LINES[k]]["excess_mean_square_nm2"] / 1000 for k in ALEXANDER_LINES)))
    if "bare" in per_case and main != "bare":
        bare = per_case["bare"]["distances"]
        if "alexander_control" in bare and bare["alexander_sox2_scr"]["excess_mean_square_nm2"] > 0:
            findings.append("In the bare chain every pair at one separation is equivalent, yet the same ratio of the "
                            "control pair to the Sox2 - SCR pair comes out at {:.2f} there: that is the scatter between "
                            "single pairs at this run length, and the ratio with cohesin ({:.2f}) has to be read "
                            "against it.".format(bare["alexander_control"]["excess_mean_square_nm2"]
                                                 / bare["alexander_sox2_scr"]["excess_mean_square_nm2"], ratio))
    checks.append(check("distance_platania", f"Median 2D distance of the Platania 2024 labels ({main_label})",
                        d["platania_sox2_scr"]["median_2d_nm"], platania["median_2d_distance_live_nm"],
                        evidence=EXPERIMENTAL, sem=d["platania_sox2_scr"]["median_2d_nm_sem"],
                        low=round(0.8 * platania["median_2d_distance_live_nm"], 1),
                        high=round(1.2 * platania["median_2d_distance_live_nm"], 1),
                        unit="nm", note=prediction + conditional + "No localization error is added. "
                                                                   "Window: the measured live median +/- 20%."))
    # Mean square distances side by side. Platania's median 2D distance is turned into a mean square 3D
    # distance as for a Gaussian coil (1.5 x median^2 / ln 2); the model values make no such assumption.
    platania_square = 1.5 * platania["median_2d_distance_live_nm"] ** 2 / math.log(2)
    categories = ["Sox2-SCR (Alexander)", "Control pair (Alexander)", "SCR-control (Alexander)", "Sox2-SCR (Platania)"]
    measured_values = [lines[ALEXANDER_LINES[k]]["excess_mean_square_nm2"] / 1000 for k in ALEXANDER_LINES]
    measured_sem = [lines[ALEXANDER_LINES[k]]["excess_mean_square_nm2_sem"] / 1000 for k in ALEXANDER_LINES]
    distance_series = [series("Measured", categories, measured_values + [platania_square / 1000], role="experiment",
                              low=[v - e for v, e in zip(measured_values, measured_sem)] + [None],
                              high=[v + e for v, e in zip(measured_values, measured_sem)] + [None])]
    for name in ("extrusion", "bare", "extrusion_ep"):
        if name in per_case:
            dd = per_case[name]["distances"]
            values = [dd[k]["excess_mean_square_nm2"] / 1000 for k in ALEXANDER_LINES] \
                + [dd["platania_sox2_scr"]["mean_square_nm2"] / 1000]
            errors = [(dd[k]["excess_mean_square_nm2_sem"] or 0) / 1000 for k in ALEXANDER_LINES] \
                + [(dd["platania_sox2_scr"]["mean_square_nm2_sem"] or 0) / 1000]
            distance_series.append(series(
                {"extrusion": "Model, cohesin and CTCF", "bare": "Model, bare chain",
                 "extrusion_ep": "Model, with E-P well"}[name], categories, values, group=name,
                low=[v - e for v, e in zip(values, errors)], high=[v + e for v, e in zip(values, errors)]))
    figures.append(figure("distances", "Mean square distance of the labelled pairs", x_label="pair",
                          y_label="mean square 3D distance (1,000 nm^2)", categories=categories, series=distance_series,
                          note=f"Model lengths use {nm} nm per bead (needs review). Alexander pairs: above the pair "
                               "14 kb apart, +/- 1 standard error. Platania: converted from the median 2D distance as "
                               "for a Gaussian coil, nothing subtracted."))
    summary["alexander2019"] = {name: {key: line[key] for key in ("genomic_separation_kb", "loci", "mean_3d_nm",
                                                                 "mean_square_3d_nm2", "mean_square_3d_nm2_sem")}
                                | {key: line[key] for key in ("excess_mean_square_nm2", "excess_mean_square_nm2_sem")
                                   if key in line} for name, line in lines.items()}
    summary["platania2024_mean_square_3d_nm2_if_gaussian"] = platania_square

    # Two-point relaxation in seconds: how fast the Sox2 - SCR vector loses its memory.
    lag_s = np.asarray(tracking["msd_lag_s"])
    data_plateau = 2.0 * data["excess_mean_square_nm2"]
    data_fraction = np.asarray(data["excess_two_point_msd_nm2"]) / data_plateau
    data_fraction_sem = np.asarray(data["excess_two_point_msd_nm2_sem"]) / data_plateau
    relaxation_series = [series("Measured (Alexander 2019)", lag_s.tolist(), data_fraction.tolist(), role="experiment",
                                low=(data_fraction - data_fraction_sem).tolist(),
                                high=(data_fraction + data_fraction_sem).tolist(), style="connected")]
    summary["alexander2019_relaxation"] = {"lag_s": lag_s.tolist(), "fraction": data_fraction.tolist()}
    reached = False
    for name in ("extrusion", "bare", "extrusion_ep"):
        if name in per_case and "_relaxation" in per_case[name]:
            times, fraction, sem = per_case[name]["_relaxation"]
            per_case[name]["relaxation"] = {"lag_s": times.tolist(), "fraction": fraction.tolist()}
            summary["cases"][name]["relaxation"] = per_case[name]["relaxation"]
            relaxation_series.append(series(
                {"extrusion": "Model, cohesin and CTCF", "bare": "Model, bare chain",
                 "extrusion_ep": "Model, with E-P well"}[name], times.tolist(), fraction.tolist(), group=name,
                style="connected", low=None if sem is None else (fraction - sem).tolist(),
                high=None if sem is None else (fraction + sem).tolist()))
            tested = main if params["time_compression"] == 1 else "bare"    # compression does not touch a bare chain
            if name == tested and times[-1] >= 100.0:
                reached = True
                at = float(np.interp(100.0, times, fraction))
                expected = float(np.interp(100.0, lag_s, data_fraction))
                tested_label = main_label if tested == main else "bare chain"
                checks.append(check("relaxation_100s", f"Sox2 - SCR two-point relaxation reached at 100 s ({tested_label})",
                                    at, expected, evidence=EXPERIMENTAL, low=round(0.5 * expected, 3),
                                    high=round(2.0 * expected, 3), unit="fraction of plateau",
                                    note=prediction + f"Conditional on {KB1_CLOCK['time_s_per_unit'] * 1000:.2f} ms per "
                                         f"time unit ({KB1_CLOCK['status']}). (MSD of the Sox2 - SCR separation vector "
                                         "minus that of the 14 kb pair) / (twice the added mean square distance). "
                                         "Window: within a factor 2 of the measurement."))
    if len(relaxation_series) > 1:
        figures.append(figure("relaxation", "How fast the Sox2 - SCR separation loses its memory",
                              x_label="lag (s)", y_label="fraction of the two-point plateau", x_scale="log",
                              series=relaxation_series,
                              note=f"Model time uses {KB1_CLOCK['time_s_per_unit'] * 1000:.2f} ms per unit (needs "
                                   "review). Both curves: two-point MSD above the 14 kb pair, over twice the added "
                                   "mean square distance. Error bars +/- 1 standard error."))
    for name in ("bare", "extrusion"):
        if not reached and name in per_case and "relaxation" in per_case[name]:
            curve = per_case[name]["relaxation"]
            findings.append("Relaxation, {}: the model's Sox2 - SCR separation has reached {:.2f} of its two-point "
                            "plateau at {:.2g} s (its longest lag here); the measurement is at {:.2f} at 20 s.".format(
                                "bare chain" if name == "bare" else "cohesin and CTCF, extrusion compressed",
                                curve["fraction"][-1], curve["lag_s"][-1], float(data_fraction[0])))
    if not reached:
        findings.append("Two-point relaxation against Alexander 2019 is not tested at this scale: it needs lags of "
                        "100 s (about {:.0f} time units). Measured fraction of the "
                        "plateau: {:.2f} at 100 s and {:.2f} at 1,000 s.".format(
                            100.0 / KB1_CLOCK["time_s_per_unit"], float(np.interp(100.0, lag_s, data_fraction)),
                            float(np.interp(1000.0, lag_s, data_fraction))))

    if "bare" in per_case and "extrusion" in per_case:
        b, e = per_case["bare"]["distances"], per_case["extrusion"]["distances"]
        findings.append("Extrusion changes the mean 3D distance of the Sox2 - SCR labels from {:.0f} to {:.0f} nm and "
                        "the Platania median 2D distance from {:.0f} to {:.0f} nm.".format(
                            b["alexander_sox2_scr"]["mean_3d_nm"], e["alexander_sox2_scr"]["mean_3d_nm"],
                            b["platania_sox2_scr"]["median_2d_nm"], e["platania_sox2_scr"]["median_2d_nm"]))
    slope_short, _ = entry["ps_slopes"][str(cutoffs[k_main])]["5-50"]
    slope_long, _ = entry["ps_slopes"][str(cutoffs[k_main])]["50-500"]
    findings.append("Contact decay exponent ({}): {:.2f} at 5-50 kb and {:.2f} at 50-500 kb; Micro-C {:.2f} and {:.2f}."
                    .format(main_label, slope_short, slope_long, data_slopes["5-50"], data_slopes["50-500"]))
    findings.append("Alexander's labels are {:.0f} nm apart on average with 14 kb between them and {:.0f} nm with 125 kb. "
                    "Taking the difference of mean squares, 111 kb adds {:.0f} thousand nm^2; Platania's median 2D "
                    "distance corresponds to {:.0f} thousand nm^2 for 114 kb. The raw distances of the two studies "
                    "disagree; these two numbers agree.".format(
                        lines[tracking["floor_line"]]["mean_3d_nm"], data["mean_3d_nm"],
                        data["excess_mean_square_nm2"] / 1000, platania_square / 1000))
    record = pooled[main][0]
    if params["time_compression"] != 1:
        findings.append("Extrusion and unloading ran {:g} times faster than the 1 kb clock allows (processivity "
                        "unchanged), with dt {:g}. Loops then turn over faster relative to chain motion than "
                        "they should.".format(params["time_compression"], params["dt"]))
    wall = 1.2 * sphere_radius(record.get("chain_beads", record["beads"])) ** 2
    chain = np.mean([_chain_r2(r, 125) for r in pooled[main]])
    findings.append("Confinement: two random points in the model's sphere are {:.0f} thousand nm^2 apart (mean square); "
                    "beads 125 kb apart are {:.0f} thousand nm^2 apart on average over the window ({}).{}"
                    .format(wall * nm * nm / 1000, chain * nm * nm / 1000, main_label,
                            " At this separation the sphere that stands in for the rest of the nucleus, not the "
                            "chain, sets the distance." if chain > 0.8 * wall else ""))
    summary["confinement"] = {"sphere_mean_square_nm2": wall * nm * nm, "chain_mean_square_125kb_nm2": chain * nm * nm}
    tau = 125 ** 2 / (3 * math.pi ** 2 * 0.08)
    findings.append("Each replica sampled {:.0f} reduced time units after burn-in, about {:.1f} relaxation times of a "
                    "125 kb segment.".format(record["time_done"] * (1 - params["burn_in_fraction"]),
                                             record["time_done"] * (1 - params["burn_in_fraction"]) / tau))
    summary["notes"] = ["Micro-C is compared by shape and ratio only; it does not give absolute contact probabilities.",
                        "One {:g} Mb chain in a density-0.3 sphere; the 2 Mb chain alone is confined beyond about "
                        "100 kb (docs/JUSUF2026.md).".format(record.get("chain_beads", record["beads"]) / 1000),
                        "CTCF capture probability = max x s / (s + half), s = peak signal over the genome-wide median "
                        "(an assumption; parameters ctcf_max_capture and ctcf_half_signal)."]
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary}
