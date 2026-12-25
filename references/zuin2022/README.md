# Zuin et al. 2022: transcription against enhancer-promoter contact

Zuin et al. (2022, Nature 604:571-577, doi:10.1038/s41586-022-04570-y) put a
Sox2 promoter driving eGFP into a 560 kb domain on mouse chromosome 15 that has
no expressed genes or active enhancers, deleted the CTCF sites inside it, and
moved the Sox2 control region (SCR) to many positions with a transposon. Each
cell line gives one enhancer position, one promoter-enhancer contact
probability (capture-C) and one expression level.

This is **not a measurement at the Sox2 locus**. It measures how a promoter
responds to contact probability, which is what a contact-to-activity rule has
to reproduce.

| File | What it holds | Made by |
| --- | --- | --- |
| `cell_lines.csv` | 216 cell lines: 139 with the full SCR (3 of them without any enhancer, contact probability 0) and 77 with a truncated SCR. Distance from the promoter (kb), contact probability, mean mRNA per cell, its error, noise (CV) | `build_reference.py` |
| `binned.csv` | The binned means the authors fitted | `build_reference.py` |
| `reference.json` | Provenance, units, the authors' best-fit parameters, RNA-count histograms of 7 clones | `build_reference.py` |
| `response_fit.json` | Fits of four response functions to the full-SCR cell lines | `fit_response.py` |

```
python tools/calibration/zuin2022/build_reference.py --cache <folder outside the repository>
python tools/calibration/zuin2022/fit_response.py
```

**Source.** The table is `codes/data/dataToFit.mat` in the authors' model-fitting
repository, https://github.com/gregroth/Zuin_Roth_2021 (commit `2574bcb`, MIT
licence), cited in the paper's Supplementary Information. The Source Data
spreadsheets on the publisher's site were not reachable; this file holds the
same per-cell-line values the authors fitted. Check: the authors' published
parameters reproduce the binned means with a root-mean-square residual of 4.8
mRNA per cell, the same as an independent least-squares fit of their model
(4.7).

## What the fits say (2026-12-25)

All models are a two-state promoter whose on rate depends on contact
probability `p` (`chromatin_studio/contact_response.py`). Unweighted least
squares on the 139 cell lines:

| Rule | Free numbers | RMS residual (mRNA per cell) | AIC above the best |
| --- | --- | --- | --- |
| Regulatory steps (Zuin's mechanistic model; best with 6 steps) | 5 | 7.0 | 0 |
| Hill function of `p` (exponent 2.9) | 5 | 7.0 | 0.8 |
| **Engine's rule, fast contacts**: on rate = base × (1 + gain × `p`) | 3 | 8.2 | 38 |
| **Engine's rule, slow contacts**: mean is a straight line in `p` | 3 | 10.6 | 110 |

The engine's regulatory-region rule multiplies the on rate while the enhancer
touches the promoter. Averaged over contacts, that is the "fast" row when
contacts flicker faster than the promoter switches and the "slow" row when
they last longer; a simulation lies between the two. Both are clearly worse
than a sigmoidal rule. The best fast-contact fit also needs zero expression
without an enhancer, against the measured 1.3 mRNA per cell.

What this does and does not show:

- It is a mean-field comparison. No simulation was run, and the engine's
  rule was not tested with its own contact dynamics.
- The scatter between cell lines at the same contact probability (about 7
  mRNA per cell) is larger than the measurement error, so position effects
  beyond contact exist. Lines beyond the domain boundary express less than
  lines inside it at equal contact probability.
- Mean expression cannot separate the on and off rates; only their ratio is
  fitted. The noise (CV) column and the RNA-count histograms can, and are in
  the reference for that purpose.
- The two sigmoidal rules cannot be told apart by these data.
- Since 2026-12-25 the engine offers the regulatory-steps rule as an option
  (`contact_response: "steps"` on an enhancer region; the linear rule stays
  the default). It has not been run against these cell lines yet.
