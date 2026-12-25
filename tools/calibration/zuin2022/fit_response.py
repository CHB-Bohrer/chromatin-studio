"""Which contact-to-activity rule do the Zuin et al. 2022 data support?

Fits the response functions of ``chromatin_studio/contact_response.py`` to the
mean expression of the cell lines with the full-length enhancer and writes
``references/zuin2022/response_fit.json``.

    python tools/calibration/zuin2022/fit_response.py

Reads only files in the repository; runs in seconds; no simulation.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from chromatin_studio.contact_response import fit, fit_steps, mean_expression  # noqa: E402

REFERENCE = REPO / "references" / "zuin2022"


def load(enhancer="full_scr"):
    with (REFERENCE / "cell_lines.csv").open(newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["enhancer"] == enhancer]
    with (REFERENCE / "binned.csv").open(newline="") as handle:
        binned = [r for r in csv.DictReader(handle) if r["enhancer"] == enhancer]
    # The table includes the lines without an enhancer (contact probability 0, no distance).
    p = np.array([float(r["contact_probability"]) for r in rows])
    y = np.array([float(r["mean_mrna"]) for r in rows])
    distance = np.array([float(r["distance_kb"]) if r["distance_kb"] else np.nan for r in rows])
    bp = np.array([float(r["contact_probability"]) for r in binned])
    by = np.array([float(r["mean_mrna"]) for r in binned])
    return p, y, distance, bp, by


def main():
    p, y, distance, bp, by = load()
    reference = json.loads((REFERENCE / "reference.json").read_text())
    published = reference["published_fit"]["parameters"]["full_scr"]
    grid = np.concatenate([[0.0], np.geomspace(0.01, 1.0, 60)])
    result = {"data": f"{p.size} cell lines: full-length SCR at {int(np.isfinite(distance).sum())} positions and "
                      f"{int(np.isnan(distance).sum())} lines without an enhancer (contact probability 0)",
              "method": "unweighted least squares on the mean mRNA per cell; AIC = n ln(SSE / n) + 2 k",
              "contact_probability_grid": grid.tolist(), "fits": {}}
    for label, (px, yx) in (("cell_lines", (p, y)), ("binned", (bp, by))):
        fits = [fit("linear", px, yx), fit("slow_contact", px, yx), fit("hill", px, yx), fit_steps(px, yx)]
        best = min(f["aic"] for f in fits)
        for f in fits:
            f["aic_minus_best"] = f["aic"] - best
            f["curve"] = mean_expression(f["model"], list(f["parameters"].values()), grid, f.get("steps")).tolist()
        result["fits"][label] = fits
    # The published mechanistic fit, evaluated on the same points (it was fitted to the binned
    # means together with the RNA-count distributions, so it is not the least-squares optimum here).
    theirs = [published["initiation_rate"], published["k_on_basal"] / published["k_off"],
              published["k_on_enhanced"] / published["k_off"], published["beta"]]
    steps = int(published["regulatory_steps"])
    for label, (px, yx) in (("cell_lines", (p, y)), ("binned", (bp, by))):
        residual = mean_expression("steps", theirs, px, steps) - yx
        result.setdefault("published_fit", {})[label] = {"sse": float(np.sum(residual ** 2)),
                                                         "rms_residual": float(np.sqrt(np.mean(residual ** 2)))}
    result["published_fit"]["curve"] = mean_expression("steps", theirs, grid, steps).tolist()
    result["published_fit"]["steps"] = steps
    # Low-contact test: what each fit predicts where the response is steepest.
    low = (p > 0.04) & (p < 0.09)
    result["low_contact_window"] = {"contact_probability": [0.04, 0.09], "cell_lines": int(low.sum()),
                                    "measured_mean": float(y[low].mean()),
                                    "predicted_mean": {f["model"]: float(np.mean(mean_expression(
                                        f["model"], list(f["parameters"].values()), p[low], f.get("steps"))))
                                        for f in result["fits"]["cell_lines"]}}
    (REFERENCE / "response_fit.json").write_text(json.dumps(result, indent=1) + "\n")
    for label, fits in result["fits"].items():
        print(label)
        for f in fits:
            extra = f" n={f['steps']}" if "steps" in f else ""
            print(f"  {f['model']:13s}{extra:5s} rms {f['rms_residual']:.2f}  AIC - best {f['aic_minus_best']:.1f}  "
                  + ", ".join(f"{k}={v:.3g}" for k, v in f["parameters"].items()))
        print(f"  published steps fit: rms {result['published_fit'][label]['rms_residual']:.2f}")
    print("low-contact window:", result["low_contact_window"])


if __name__ == "__main__":
    main()
