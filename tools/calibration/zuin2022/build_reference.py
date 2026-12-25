"""Build the Zuin et al. 2022 enhancer-distance reference (``references/zuin2022/``).

Zuin et al. (Nature 604:571) moved the Sox2 control region (SCR) to many
positions around a Sox2 promoter-eGFP reporter in a neutral 560 kb domain on
mouse chromosome 15 and measured expression in each cell line. The per-cell-line
table they fitted (enhancer position, promoter-enhancer contact probability
from capture-C, mean mRNA per cell, noise) is ``codes/data/dataToFit.mat`` in
the authors' model-fitting repository (MIT licence). This script converts it to
text files and copies the published best-fit parameters.

    python tools/calibration/zuin2022/build_reference.py --cache <folder outside the repository>

Needs ``scipy`` (to read the MATLAB files). Nothing here is needed to run the
application.
"""

import argparse
import csv
import hashlib
import io
import json
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
from scipy.io import loadmat

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "references" / "zuin2022"
SOURCE_REPOSITORY = "https://github.com/gregroth/Zuin_Roth_2021"
SOURCE_COMMIT = "2574bcbc922cdf24a24771e4622e38c0c86961b1"
ARCHIVE = f"https://codeload.github.com/gregroth/Zuin_Roth_2021/tar.gz/{SOURCE_COMMIT}"
DATA = "codes/data/dataToFit.mat"
FITS = {"full_scr": "codes/approximation_mechanistic_model/bestfit_fullSCR.mat",
        "truncated_scr": "codes/approximation_mechanistic_model/bestfit_truncatedSCR.mat"}
# Order of ``bestfit_param`` in the authors' mean_rna.m (approximation_mechanistic_model).
FIT_PARAMETERS = ["regulatory_steps", "k_on_basal", "k_on_enhanced", "k_off", "initiation_rate", "beta"]


def fetch(url, path):
    path = Path(path)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(url, headers={"User-Agent": "chromatin-studio-reference-builder"})
        with urllib.request.urlopen(request, timeout=600) as response:
            path.write_bytes(response.read())
    return path


def member(archive, name):
    with tarfile.open(archive) as tar:
        for item in tar.getmembers():
            if item.name.endswith("/" + name):
                return tar.extractfile(item).read()
    raise SystemExit(f"{name} is not in the archive.")


def column(values):
    return np.asarray(values, dtype=float).ravel()


def number(value):
    return "" if not np.isfinite(value) else f"{value:.6g}"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cache", required=True, help="download folder outside the repository")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    archive = fetch(ARCHIVE, Path(args.cache) / f"Zuin_Roth_2021-{SOURCE_COMMIT[:12]}.tar.gz")
    raw = member(archive, DATA)
    data = loadmat(io.BytesIO(raw))

    # One row per cell line. Distances are signed kb from the promoter.
    rows = 0
    with (OUT / "cell_lines.csv").open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["enhancer", "distance_kb", "contact_probability", "mean_mrna", "mean_mrna_error",
                         "cv", "cv_error"])
        for enhancer, suffix in (("full_scr", "l"), ("truncated_scr", "s")):
            table = [column(data[f"{key}alldata_{suffix}"]) for key in ("dist", "cp", "tr", "err", "cv", "errCV")]
            if len({len(values) for values in table}) != 1:
                raise SystemExit(f"Columns of the {enhancer} table differ in length.")
            for line in zip(*table):
                writer.writerow([enhancer] + [number(value) for value in line])
                rows += 1
    # The binned means the authors fitted (first row: no enhancer).
    with (OUT / "binned.csv").open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["enhancer", "distance_bin_kb", "contact_probability", "mean_mrna", "mean_mrna_error",
                         "cv", "cv_error"])
        for enhancer, suffix in (("full_scr", "l"), ("truncated_scr", "s")):
            table = [column(data[f"{key}data_{suffix}"]) for key in ("dist", "cp", "tr", "err", "cv", "errCV")]
            for line in zip(*table):
                writer.writerow([enhancer] + [number(value) for value in line])
    # Single-molecule RNA FISH clones: RNA-count histograms.
    clones = []
    for index, name in enumerate(data["clonename"].ravel()):
        clones.append({"clone": str(np.asarray(name).ravel()[0]),
                       "contact_probability": float(column(data["cpfish"])[index]),
                       "mean_mrna": float(column(data["meanfish"])[index]), "cv": float(column(data["cvfish"])[index]),
                       "bin_edges": column(data["edges"].ravel()[index]).tolist(),
                       "frequency": column(data["dataVal"].ravel()[index]).tolist()})
    fits = {}
    for enhancer, path in FITS.items():
        fit = loadmat(io.BytesIO(member(archive, path)))
        fits[enhancer] = dict(zip(FIT_PARAMETERS, column(fit["bestfit_param"]).tolist()))
    record = {
        "citation": "Zuin et al. (2022) Nature 604:571-577", "doi": "10.1038/s41586-022-04570-y",
        "source_repository": SOURCE_REPOSITORY, "source_commit": SOURCE_COMMIT, "source_licence": "MIT",
        "source_file": DATA, "source_sha256": hashlib.sha256(raw).hexdigest(),
        "cell_lines": rows,
        "units": {"distance_kb": "enhancer position minus promoter position, kb",
                  "contact_probability": "capture-C contact probability with the promoter, 1 next to it",
                  "mean_mrna": "mean mRNA per cell (eGFP calibrated by single-molecule RNA FISH)",
                  "rates": "per mean mRNA lifetime"},
        "published_fit": {
            "model": "apparent two-state model: the on rate rises from k_on_basal to k_on_enhanced with "
                     "H = a^n (1 - a) / (1 - a^(n + 1)), a = beta x contact probability, n regulatory steps; "
                     "mean = initiation_rate x k_on / (k_on + k_off)",
            "parameters": fits,
            "note": "Copied from bestfit_fullSCR.mat and bestfit_truncatedSCR.mat; the truncated SCR refits "
                    "k_on_enhanced only."},
        "fish_clones": clones,
    }
    (OUT / "reference.json").write_text(json.dumps(record, indent=1) + "\n")
    print(f"{rows} cell lines; {len(clones)} FISH clones; published fit: {fits['full_scr']}")


if __name__ == "__main__":
    main()
