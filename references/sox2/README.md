# Sox2 locus reference (mouse ES cells)

Public data behind the Sox2 locus model (`chromatin_studio/loci.py`) and its
comparison study (`chromatin_studio/components/sox2_locus.py`). Window:
mm10 chr3:33,650,000-35,650,000, 1 kb per bead, the Sox2 start at bead 1000.

| File | What it holds | Made by |
| --- | --- | --- |
| `locus.json` | Window, Sox2 gene, SCR and its elements, imaging label positions, CTCF peaks with motif strand, Micro-C metadata, checksums | `build_reference.py` |
| `microc_window_1kb.npz` | Raw Micro-C counts and balancing weights of the 2 Mb window (upper triangle, 1 kb) | `build_reference.py` |
| `microc_ps_1kb.csv` | Balanced contact frequency against separation, 0-2,000 kb, from the 10 Mb around Sox2 | `build_reference.py` |
| `measurements.json` | Published numbers read from the papers, each with the text it was read from | written by hand, 2026-12-25 |
| `alexander2019_tracking.json` | Summary of the deposited per-frame tracks of Alexander et al. 2019: per cell line the number of loci and frames, distance statistics and histograms, mean square distance, two-point mean squared displacement at 20-1,200 s, and the same above the deletion line | `build_reference.py` |

Rebuild (downloads about 60 MB into a cache outside the repository):

```
python tools/calibration/sox2-locus/build_reference.py --cache <folder outside the repository>
```

## Sources and terms

| Source | Used for | Terms |
| --- | --- | --- |
| Hsieh et al. 2020, Micro-C of mouse ES cells, 4DN file `4DNFINNZDDXV` (experiment set `4DNES14CNC1I`) | Contact map and decay | 4DN open data; cite the paper and the 4DN Data Portal |
| ENCODE CTCF ChIP-seq, `ENCSR362VNF` (peaks `ENCFF347BWU`, primary) and `ENCSR000CCB` (`ENCFF508CKL`, second opinion) | Position and strength of CTCF sites | ENCODE data are free to use without restriction; cite the consortium |
| NCBI `NC_000069.6` (GRCm38.p6 chromosome 3), 33.15-36.15 Mb | Motif strand; coordinate check | Public domain |
| JASPAR 2022 `MA0139.1` (CTCF) | Motif scoring | CC BY 4.0 |
| Alexander et al. 2019 (eLife 8:e41769), supplementary file 4 (per-frame tracks), from the PubMed Central open-access bucket | Distances and motion of the label pairs | CC BY 4.0; only summary statistics are stored here, the 30 MB table stays in the cache |
| Alexander 2019, Platania 2024, Chen 2014, Zuin 2022, Goel 2023 | Numbers in `measurements.json` | Facts read from the publications; no figure or table is copied |
| Zuin et al. 2022 per-cell-line table | Contact-to-activity rule | See [`../zuin2022/README.md`](../zuin2022/README.md) |

## What was checked

- **Coordinates.** The first 30 bases of the Sox2 coding sequence occur exactly
  once in the downloaded sequence, at chr3:34,650,416, inside the annotated
  gene (34,650,005-34,652,461). The SCR is given in mm9 by Alexander et al. 2019
  (chr3:34,653,927-34,660,927); it is shifted by +101,078 bp to mm10, the
  offset of the Sox2 gene between the two assemblies, which puts it 105-112 kb
  beyond the Sox2 start, as the papers describe it.
- **Micro-C file.** The matrix has the mm10 number of 1 kb bins. The portal
  warns that this cooler version could write duplicate pixels; the window
  (346,998 pixels) and the 10 Mb around it have none. 42 of the 2,000 bins have
  no balancing weight and are left out of every comparison.
- **CTCF orientation.** 22 of the 32 peaks in the window carry a motif scoring
  at least 10 bits within 100 bp of the summit; 2.5% of random 219 bp windows
  from the same region reach that score. The site 2 kb upstream of Sox2 points
  toward the SCR and the SCR site points back, the convergent pair reported in
  the literature. Peaks without a motif are kept in the file but place no
  barrier.

## What the sources turned out to be

- **Zuin et al. 2022 is not a measurement at the Sox2 locus.** It moves the
  Sox2 control region around a Sox2 promoter-reporter placed in a neutral
  560 kb domain on chromosome 15. It tests how transcription depends on contact
  probability, so it belongs with a contact-to-activity rule, not with the
  Sox2 window here. Its per-cell-line table was found in the authors' code
  repository and is in [`../zuin2022/`](../zuin2022/README.md).
- **Alexander's distances carry a large offset.** The deposited tracks
  reproduce the paper's mean 3D distance for the Sox2-SCR pair (338.6 nm
  against 339 nm printed). The line with 1-112 kb deleted keeps the labels
  14 kb apart and still measures 253 nm. Localization error of 10-50 nm per
  axis adds at most about 15,000 nm2 to a mean square distance of 84,200 nm2,
  so most of the offset is real separation of the label signals, not noise.
  What it is made of (label arrays of several kb, their bound proteins) is not
  resolved here.
- **Above that line, the two live-imaging studies agree.** The Sox2-SCR pair
  adds 56,600 +/- 12,100 nm2 of mean square distance for 111 kb. Platania 2024's
  median 2D distance of 164 nm corresponds, for a Gaussian coil, to 58,200 nm2
  in 3D for 114 kb. The raw numbers (339 nm mean 3D, 164 nm median 2D) differ
  by 2.1 where a Gaussian coil gives 1.35. The subtraction is this
  repository's reading; the paper uses the deletion line as its picture of a
  permanent Sox2-SCR contact.
- **Every line relaxes on the same slow curve, the 14 kb line included.** The
  two-point mean squared displacement of the separation vector is 15-22% of
  its plateau (twice the mean square distance) at 20 s and 60-65% at 1,000 s
  in all five ES lines. A 14 kb pair has no chain relaxation that slow in any
  model here, so the slow part belongs to whatever makes the offset (or to
  motion of the nucleus), not to the 111 kb of chromatin between the labels.
  Subtracting the deletion line's curve removes it only if the two add, and
  also removes motion the two lines share; the raw curve keeps all of it. The
  true relative motion of the pair lies between the two. This data set
  therefore constrains distances well and dynamics poorly.
- **Platania 2024's deposited tables** are CC BY-NC and are not used; only the
  published median is.
- **Region Capture Micro-C (Goel 2023)** resolves the Sox2-SCR contact far
  better than the genome-wide map but is aligned to mm39 and its files were not
  reachable. It is the natural replacement for the 1 kb window used here.
- **Chen et al. 2014** (Sox2 residence times) could be read only from its
  abstract; the values match those already used by the `tf_binding` study.

Not included: any H3K27ac or accessibility track (the enhancer elements are
placed from the literature), allele-specific data, and the raw downloads.
