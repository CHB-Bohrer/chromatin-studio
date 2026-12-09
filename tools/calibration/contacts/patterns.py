"""H3K9me3 patterns for the contact calibration.

A pattern gives every 1 kb bead a count n in 0..5 of H3K9me3 nucleosomes; the fine
chain places those n marks on randomly chosen nucleosomes of the bead.

* "blocks" (training): blocks of ``block`` beads, each block one count drawn
  uniformly from 0..5, so every pair of counts meets at every separation.
* "domains" (held out): a different, more realistic layout never used in fitting.
  Heterochromatin domains of random length (5-60 beads) alternate with
  euchromatin stretches (5-60 beads); inside a domain counts are 3-5, outside
  0-1, with each bead drawn independently.

Further held-out layouts for the combination tests (2026-12-09):

* "scatter": every bead an independent count 0..5 (no domains at all).
* "large": like "domains" but with domains and gaps of 100-300 beads.
* "sparse": weak heterochromatin, domains of 5-60 beads with counts 1-2
  alternating with unmarked stretches.
"""
import numpy as np

K = 5


def bead_counts(kind, replicas, beads, rng, block=20):
    out = np.zeros((replicas, beads), dtype=int)
    for b in range(replicas):
        if kind == "blocks":
            for start in range(0, beads, block):
                out[b, start:start + block] = rng.integers(0, K + 1)
        elif kind == "domains":
            i, hetero = 0, bool(rng.integers(0, 2))
            while i < beads:
                length = int(rng.integers(5, 61))
                values = rng.integers(3, 6, length) if hetero else rng.integers(0, 2, length)
                out[b, i:i + length] = values[:beads - i]
                i += length
                hetero = not hetero
        elif kind == "scatter":
            out[b] = rng.integers(0, K + 1, beads)
        elif kind in ("large", "sparse"):
            lo_len, hi_len = (100, 301) if kind == "large" else (5, 61)
            hetero_counts, eu_counts = ((3, 6), (0, 2)) if kind == "large" else ((1, 3), (0, 1))
            i, hetero = 0, bool(rng.integers(0, 2))
            while i < beads:
                length = int(rng.integers(lo_len, hi_len))
                values = rng.integers(*(hetero_counts if hetero else eu_counts), length)
                out[b, i:i + length] = values[:beads - i]
                i += length
                hetero = not hetero
        else:
            raise ValueError(kind)
    return out


def fine_classes(counts, rng):
    """Per-nucleosome class (1 = H3K9me3) with n marks placed at random inside each bead."""
    B, M = counts.shape
    fine = np.zeros((B, M * K), dtype=int)
    for b in range(B):
        for m in range(M):
            n = counts[b, m]
            if n:
                fine[b, m * K + rng.choice(K, n, replace=False)] = 1
    return fine
