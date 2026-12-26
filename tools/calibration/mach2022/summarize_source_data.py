"""Summarize the published source data of Mach et al. 2022 for the 150 kb TetO-LacO pair.

Reads three Source Data workbooks of the paper (Nat Genet 54:1907-1918,
doi:10.1038/s41588-022-01232-7, CC BY 4.0; open-access set of PubMed Central, PMC9729113)
and writes ``references/mach2022/mach2022-150kb-summary.json``: the distance statistics of
every condition, the same-locus control that measures the localization error, and the
radial MSD curves. Nothing is corrected or fitted here; the distances include the error.

    python tools/calibration/mach2022/summarize_source_data.py --source FOLDER [--download]

FOLDER holds (or, with --download, receives) the three workbooks. It must be outside the
repository: the workbooks are not committed.
"""
from __future__ import annotations

import argparse
import json
import os
import urllib.request

import numpy as np
import pandas as pd

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9729113.1/41588_2022_1232_MOESM%d_ESM.xlsx"
FILES = {11: "distances (Fig. 4)", 20: "same-locus control (Extended Data Fig. 6)", 21: "radial MSD (Extended Data Fig. 7)"}
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def workbook(folder, number, download):
    path = os.path.join(folder, f"41588_2022_1232_MOESM{number}_ESM.xlsx")
    if not os.path.exists(path):
        if not download:
            raise SystemExit(f"{path} is missing; pass --download or fetch {BASE % number}")
        urllib.request.urlretrieve(BASE % number, path)
    return path


def condition(series):
    return series.astype(str).str.replace("'", "").str.replace(" ", "")


def summarize(folder, download=False):
    f11, f20, f21 = (workbook(folder, n, download) for n in (11, 20, 21))
    out = {
        "description": "Summary of published source data for the TetO-LacO pair 150 kb apart in mouse embryonic stem cells "
                       "(chr15 'neutral' TAD), computed from the Source Data files of Mach et al. 2022, Nat Genet 54:1907-1918, "
                       "doi:10.1038/s41588-022-01232-7 (CC BY 4.0), as deposited in the PubMed Central open-access set (PMC9729113). "
                       "Distances are 3D, in micrometres, and include the localization error; nothing here is corrected or fitted.",
        "evidence": "published measurement, summarized; not a simulation result",
        "source_files": {
            "distances": "41588_2022_1232_MOESM11_ESM.xlsx, sheet Figure4E (one distance per frame)",
            "radial_msd_ensemble": "41588_2022_1232_MOESM21_ESM.xlsx, sheets Ext.Dat.7A (+RAD21) and Ext.Dat.7B (-RAD21), "
                                   "columns x1, y1, yerr1 (targeted pair)",
            "radial_msd_per_track": "41588_2022_1232_MOESM21_ESM.xlsx, sheet Ext.Dat.7C",
            "control": "41588_2022_1232_MOESM20_ESM.xlsx, sheet Ext.Dat.6E (same locus seen in two colours)"},
        "imaging": {"frame_interval_s": 30, "duration_h": 3, "rad21_depletion": "dTAG-13 500 nM, 2 h before imaging",
                    "genomic_separation_kb": 150},
        "trajectories": "doi:10.5281/zenodo.6627715 (not used here)",
        "written_by": "tools/calibration/mach2022/summarize_source_data.py"}

    control = pd.read_excel(f20, sheet_name="Ext.Dat.6E", header=1).iloc[:, 0].dropna().to_numpy(float)
    out["control_same_locus"] = {"n": int(len(control)), "mean_um": float(control.mean()), "sd_um": float(control.std()),
                                 "mean_square_um2": float((control ** 2).mean())}

    frames = pd.read_excel(f11, sheet_name="Figure4E", header=1)
    frames["condition"] = condition(frames["condition"])
    out["distance_by_condition"] = {}
    for name, group in frames.groupby("condition"):
        d = group["distance"].to_numpy(float)
        out["distance_by_condition"][name] = {"n_frames": int(len(d)), "mean_um": float(d.mean()),
                                              "median_um": float(np.median(d)), "mean_square_um2": float((d ** 2).mean())}

    out["radial_msd_ensemble_targeted_pair"] = {}
    for sheet, name in (("Ext.Dat.7A", "with_RAD21"), ("Ext.Dat.7B", "RAD21_depleted")):
        table = pd.read_excel(f21, sheet_name=sheet)
        table = table[table["x1"].notna()]
        out["radial_msd_ensemble_targeted_pair"][name] = {
            "lag_s": [float(v) for v in table["x1"]], "radial_msd_um2": [float(v) for v in table["y1"]],
            "sem_um2": [float(v) for v in table["yerr1"]]}

    tracks = pd.read_excel(f21, sheet_name="Ext.Dat.7C", header=1)
    tracks["condition"] = condition(tracks["condition"])
    out["radial_msd_per_track_mean_by_condition"] = {}
    for name, group in tracks.groupby("condition"):
        by_lag = group.groupby("Time")["Time averaged MSD"]
        mean, count, sd = by_lag.mean(), by_lag.size(), by_lag.std()
        out["radial_msd_per_track_mean_by_condition"][name] = {
            "lag_s": [float(v) for v in mean.index], "mean_um2": [float(v) for v in mean],
            "sem_over_tracks_um2": [float(v) for v in (sd / np.sqrt(count)).fillna(0.0)], "tracks": [int(v) for v in count]}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--source", required=True, help="folder with the three Source Data workbooks (outside the repository)")
    parser.add_argument("--download", action="store_true", help="fetch missing workbooks from the PubMed Central open-access set")
    parser.add_argument("--out", default=os.path.join(ROOT, "references", "mach2022", "mach2022-150kb-summary.json"))
    args = parser.parse_args()
    summary = summarize(args.source, args.download)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=1)
        handle.write("\n")
    for name, row in summary["distance_by_condition"].items():
        print(f"{name}: {row['n_frames']} frames, mean {1000 * row['mean_um']:.0f} nm, mean square {row['mean_square_um2']:.4f} um2")
    print(f"control: mean {1000 * summary['control_same_locus']['mean_um']:.0f} nm, "
          f"mean square {summary['control_same_locus']['mean_square_um2']:.4f} um2")
    print(args.out)


if __name__ == "__main__":
    main()
