"""Build the public reference data for the Sox2 locus in mouse ES cells (mm10).

Writes into ``references/sox2/``:

- ``locus.json``: the model window, the Sox2 gene and its named enhancers, and
  every CTCF ChIP-seq peak in the window with the strand and score of its best
  CTCF motif.
- ``microc_window_1kb.npz``: Micro-C counts (upper triangle, sparse) and the
  file's own balancing weights for the window at 1 kb.
- ``microc_ps_1kb.csv``: contact frequency against genomic separation in the
  10 Mb neighbourhood.

Downloads go to ``--cache`` (a folder outside the repository; nothing is
downloaded again when the file is already there):

    python tools/calibration/sox2-locus/build_reference.py --cache /path/to/cache

Needs ``cooler``, ``h5py``, ``fsspec`` and ``aiohttp`` for the Micro-C file
(read by HTTP range requests, about 30 MB of a 5.2 GB file) and ``pyjaspar``
for the CTCF matrix. None of these is needed to run the model or the study;
they are needed only to rebuild the reference files. Sources, licences and what
was checked are in ``references/sox2/README.md``.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import urllib.request
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "references" / "sox2"

ASSEMBLY = "mm10 (GRCm38)"
CHROM = "chr3"
NCBI_CHR3 = "NC_000069.6"                       # GRCm38.p6 chromosome 3
WINDOW = (33_650_000, 35_650_000)               # 2 Mb, Sox2 TSS at the centre
NEIGHBOURHOOD = (29_650_000, 39_650_000)        # for P(s)
BIN = 1000

MICROC_URL = ("https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/"
              "fd951289-11cf-4919-8105-816123555f76/4DNFINNZDDXV.mcool")
CTCF_PEAKS = {
    # experiment: (file, URL)
    "ENCSR362VNF": ("ENCFF347BWU", "https://encode-public.s3.amazonaws.com/2016/12/08/"
                                   "50a95dd3-cd96-4c84-a9f6-a0c0c0630e45/ENCFF347BWU.bed.gz"),
    "ENCSR000CCB": ("ENCFF508CKL", "https://encode-public.s3.amazonaws.com/2016/12/13/"
                                   "668ed962-5c0a-4f80-ab66-c4de8ff64ade/ENCFF508CKL.bed.gz"),
}
SEQUENCE_URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={id}"
                "&seq_start={start}&seq_stop={stop}&rettype=fasta&retmode=text")

# First 30 nt of the Sox2 coding sequence (NM_011443). Used only to check that
# the downloaded sequence and the coordinates below refer to the same genome.
SOX2_CDS_START = "ATGTATAACATGATGGAGACGGAGCTGAAG"
# RefSeq NM_011443 on mm10: chr3:34,650,005-34,652,461, plus strand, one exon.
SOX2_GENE = (34_650_005, 34_652_461)
# Sox2 control region. Alexander et al. 2019 give mm9 chr3:34,653,927-34,660,927;
# mm9 and mm10 differ by +101,078 bp here (Sox2 starts at 34,548,927 in mm9).
MM9_TO_MM10 = 101_078
SCR_MM9 = (34_653_927, 34_660_927)
MOTIF_ID = "MA0139.1"
MOTIF_FLANK = 100                               # bp each side of the peak summit
MOTIF_MIN_BITS = 10.0                           # log-odds score needed to call an orientation
BACKGROUND_WINDOWS = 2000                       # random windows used to state how rare that score is


def fetch(url, path):
    path = Path(path)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(url, headers={"User-Agent": "chromatin-studio-reference-builder"})
        with urllib.request.urlopen(request, timeout=600) as response:
            path.write_bytes(response.read())
    return path


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_sequence(cache):
    start, stop = WINDOW[0] - 500_000, WINDOW[1] + 500_000
    path = fetch(SEQUENCE_URL.format(id=NCBI_CHR3, start=start + 1, stop=stop),
                 Path(cache) / f"{NCBI_CHR3}_{start}_{stop}.fa")
    lines = path.read_text().splitlines()
    sequence = "".join(lines[1:]).upper()
    if len(sequence) != stop - start:
        raise SystemExit(f"Sequence length {len(sequence)} does not match the request ({stop - start}).")
    return start, sequence, lines[0], path


def ctcf_matrix():
    """Log-odds matrix (rows A, C, G, T) of JASPAR MA0139.1 and its count matrix."""
    from pyjaspar import jaspardb
    motif = jaspardb(release="JASPAR2022").fetch_motif_by_id(MOTIF_ID)
    counts = np.array([motif.counts[base] for base in "ACGT"], dtype=float)
    probabilities = (counts + 0.25) / (counts.sum(axis=0) + 1.0)
    return np.log2(probabilities / 0.25), counts


def best_motif(sequence, offset, summit, log_odds):
    """Best match of the matrix within MOTIF_FLANK of a peak summit, both strands."""
    width = log_odds.shape[1]
    reverse = log_odds[::-1, ::-1]
    index = {"A": 0, "C": 1, "G": 2, "T": 3}
    lo = max(0, summit - MOTIF_FLANK - offset)
    hi = min(len(sequence) - width, summit + MOTIF_FLANK - offset)
    best = (-math.inf, None, None)
    for position in range(lo, hi + 1):
        word = sequence[position:position + width]
        if "N" in word:
            continue
        codes = [index[base] for base in word]
        for strand, matrix in (("+", log_odds), ("-", reverse)):
            score = float(sum(matrix[code, k] for k, code in enumerate(codes)))
            if score > best[0]:
                best = (score, strand, offset + position)
    return best


def read_peaks(path):
    rows = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            f = line.split("\t")
            if f[0] == CHROM and int(f[2]) > WINDOW[0] and int(f[1]) < WINDOW[1]:
                rows.append({"start": int(f[1]), "end": int(f[2]), "signal": float(f[6]),
                             "summit": int(f[1]) + int(f[9])})
    return sorted(rows, key=lambda r: r["start"])


def genome_wide_median_signal(path):
    with gzip.open(path, "rt") as handle:
        return float(np.median([float(line.split("\t")[6]) for line in handle]))


def build_ctcf(cache, offset, sequence):
    log_odds, counts = ctcf_matrix()
    best_possible = float(log_odds.max(axis=0).sum())
    # How often a random window of the same width reaches the threshold by chance.
    rng = np.random.default_rng(20261225)
    starts = rng.integers(offset + 1000, offset + len(sequence) - 1000, BACKGROUND_WINDOWS)
    background = np.array([best_motif(sequence, offset, int(start), log_odds)[0] for start in starts])
    files, medians, peaks = {}, {}, {}
    for experiment, (accession, url) in CTCF_PEAKS.items():
        path = fetch(url, Path(cache) / f"{accession}.bed.gz")
        files[experiment] = {"file": accession, "url": url, "sha256": sha256(path)}
        medians[experiment] = genome_wide_median_signal(path)
        peaks[experiment] = read_peaks(path)
    primary, second = list(CTCF_PEAKS)
    sites = []
    for peak in peaks[primary]:
        score, strand, position = best_motif(sequence, offset, peak["summit"], log_odds)
        other = [p for p in peaks[second] if p["start"] <= peak["end"] and p["end"] >= peak["start"]]
        sites.append({
            "position": peak["summit"], "peak": [peak["start"], peak["end"]],
            "signal": round(peak["signal"], 3),
            "signal_over_median": round(peak["signal"] / medians[primary], 3),
            "second_experiment_signal_over_median":
                round(max(p["signal"] for p in other) / medians[second], 3) if other else None,
            "motif_strand": strand if score >= MOTIF_MIN_BITS else None,
            "motif_start": position, "motif_score_bits": round(score, 2)})
    return {"motif": {"id": MOTIF_ID, "source": "JASPAR 2022 (pyjaspar)", "pseudocount": 0.25,
                      "flank_bp": MOTIF_FLANK, "minimum_score_bits": MOTIF_MIN_BITS,
                      "best_possible_score_bits": round(best_possible, 3),
                      "background_windows": BACKGROUND_WINDOWS,
                      "background_fraction_reaching_minimum": round(float(np.mean(background >= MOTIF_MIN_BITS)), 4),
                      "background_score_percentiles_bits": {"50": round(float(np.percentile(background, 50)), 2),
                                                            "99": round(float(np.percentile(background, 99)), 2)},
                      "counts_ACGT": counts.astype(int).tolist()},
            "experiments": {experiment: dict(files[experiment], genome_wide_median_signal=round(medians[experiment], 3),
                                             peaks_in_window=len(peaks[experiment]))
                            for experiment in CTCF_PEAKS},
            "primary_experiment": primary, "sites": sites}


def build_microc(cache):
    import cooler
    import fsspec
    import h5py
    raw_path = Path(cache) / "microc_4DNFINNZDDXV_chr3_29.65_39.65Mb_1kb.npz"
    if not raw_path.exists():
        handle = fsspec.open(MICROC_URL, "rb", block_size=8 * 1024 * 1024, cache_type="blockcache").open()
        clr = cooler.Cooler(h5py.File(handle, "r")[f"resolutions/{BIN}"])
        region = (CHROM, *NEIGHBOURHOOD)
        bins = clr.bins().fetch(region)
        first = clr.offset(region)
        pixels = clr.pixels().fetch(region)
        pixels = pixels[pixels.bin2_id < first + len(bins)]
        np.savez_compressed(raw_path, i=(pixels.bin1_id - first).to_numpy(np.int32),
                            j=(pixels.bin2_id - first).to_numpy(np.int32),
                            count=pixels["count"].to_numpy(np.int32), weight=bins["weight"].to_numpy(float),
                            total_contacts=int(clr.info["sum"]), nbins=int(clr.info["nbins"]))
    raw = np.load(raw_path)
    i, j, count, weight = raw["i"], raw["j"], raw["count"], raw["weight"]
    n = weight.size
    # P(s): mean balanced contact frequency per pair of valid bins at separation s.
    valid = np.isfinite(weight)
    balanced = count * weight[i] * weight[j]
    separation = j - i
    max_s = 2000
    keep = np.isfinite(balanced) & (separation <= max_s)
    total = np.bincount(separation[keep], weights=balanced[keep], minlength=max_s + 1)
    raw_total = np.bincount(separation[keep], weights=count[keep], minlength=max_s + 1)
    pairs = np.array([np.sum(valid[:n - s] & valid[s:]) for s in range(max_s + 1)], dtype=float)
    with (OUT / "microc_ps_1kb.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["separation_kb", "balanced_frequency", "raw_contacts", "valid_bin_pairs"])
        for s in range(max_s + 1):
            writer.writerow([s, f"{total[s] / pairs[s]:.8g}" if pairs[s] else "", int(raw_total[s]), int(pairs[s])])
    # The model window, as a sparse upper triangle of raw counts.
    lo = (WINDOW[0] - NEIGHBOURHOOD[0]) // BIN
    hi = (WINDOW[1] - NEIGHBOURHOOD[0]) // BIN
    inside = (i >= lo) & (j < hi)
    np.savez_compressed(OUT / "microc_window_1kb.npz", i=(i[inside] - lo).astype(np.int16),
                        j=(j[inside] - lo).astype(np.int16), count=count[inside].astype(np.int32),
                        weight=weight[lo:hi].astype(np.float64), start=np.int64(WINDOW[0]), bin=np.int64(BIN))
    return {"file": "4DNFINNZDDXV", "experiment_set": "4DNES14CNC1I", "url": MICROC_URL,
            "resolution_bp": BIN, "balancing": "the file's own 'weight' column (cooler iterative correction)",
            "genome_wide_contacts": int(raw["total_contacts"]),
            "window_contacts": int(count[inside].sum()), "window_pixels": int(inside.sum()),
            "window_bins_without_weight": int(np.sum(~valid[lo:hi])),
            "neighbourhood": [CHROM, *NEIGHBOURHOOD], "ps_max_separation_kb": max_s}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cache", required=True, help="download folder outside the repository")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    offset, sequence, header, sequence_path = load_sequence(args.cache)

    cds = sequence.find(SOX2_CDS_START)
    if cds < 0 or sequence.find(SOX2_CDS_START, cds + 1) >= 0:
        raise SystemExit("The Sox2 coding start was not found exactly once in the downloaded sequence.")
    cds_start = offset + cds + 1                                   # 1-based
    if not SOX2_GENE[0] <= cds_start <= SOX2_GENE[1]:
        raise SystemExit(f"Sox2 coding start at {cds_start} lies outside the annotated gene {SOX2_GENE}.")

    scr = (SCR_MM9[0] + MM9_TO_MM10, SCR_MM9[1] + MM9_TO_MM10)
    tss = SOX2_GENE[0]

    def element(name, start, end, kind, source):
        return {"id": name, "kind": kind, "start": int(start), "end": int(end),
                "offset_from_tss_kb": [round((start - tss) / 1000, 1), round((end - tss) / 1000, 1)], "source": source}

    zhou = "Zhou et al. 2014 (doi:10.1101/gad.248526.114): named by distance from the Sox2 start in kb"
    elements = [
        element("Sox2", *SOX2_GENE, "gene", "RefSeq NM_011443 on mm10, plus strand, single exon"),
        element("SCR", *scr, "enhancer",
                "Alexander et al. 2019 (doi:10.7554/eLife.41769), mm9 chr3:34,653,927-34,660,927 shifted to mm10"),
        # Placed from their names; 1 kb each. They are labels for model regions, not mapped boundaries.
        element("SRR107", tss + 107_000, tss + 108_000, "enhancer", zhou + "; inside the SCR"),
        element("SRR111", tss + 111_000, tss + 112_000, "enhancer", zhou + "; inside the SCR"),
        element("SRR18", tss + 18_000, tss + 19_000, "enhancer",
                zhou + "; reporter activity, deletion has no effect on Sox2 in ES cells"),
    ]
    labels = {
        "alexander2019_sox2": tss - 8_000, "alexander2019_scr": scr[1] + 5_000,
        "alexander2019_control_a": tss + 43_000, "alexander2019_control_b": tss + 164_000,
        "alexander2019_scr_control_b": tss + 242_000,
        "platania2024_promoter": tss - 5_500, "platania2024_scr": (scr[0] + scr[1]) // 2,
    }
    locus = {
        "assembly": ASSEMBLY, "chromosome": CHROM, "window": list(WINDOW), "bp_per_bead": BIN,
        "cell_type": "mouse embryonic stem cells",
        "sequence": {"accession": NCBI_CHR3, "header": header.lstrip(">"),
                     "range_0based": [offset, offset + len(sequence)], "sha256": sha256(sequence_path)},
        "checks": {"sox2_coding_start_1based": cds_start,
                   "sox2_coding_start_inside_annotated_gene": True,
                   "mm9_to_mm10_shift_bp": MM9_TO_MM10},
        "elements": elements,
        "imaging_labels": {key: int(value) for key, value in labels.items()},
        "ctcf": build_ctcf(args.cache, offset, sequence),
        "microc": build_microc(args.cache),
    }
    (OUT / "locus.json").write_text(json.dumps(locus, indent=1) + "\n")
    oriented = [s for s in locus["ctcf"]["sites"] if s["motif_strand"]]
    print(f"Sox2 coding start at {CHROM}:{cds_start:,}; SCR {scr[0]:,}-{scr[1]:,}")
    print(f"CTCF peaks in window: {len(locus['ctcf']['sites'])}, with an oriented motif: {len(oriented)}")
    print(f"Micro-C contacts in window: {locus['microc']['window_contacts']:,}")


if __name__ == "__main__":
    main()
