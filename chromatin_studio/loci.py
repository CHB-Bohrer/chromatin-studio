"""Models of real genomic loci, built from the public annotation in ``references/``.

The first locus is Sox2 in mouse ES cells (mm10 chr3:33.65-35.65 Mb at 1 kb per
bead, the Sox2 start at bead 1000). The annotation (gene, named enhancers,
CTCF ChIP-seq peaks with motif strand) is ``references/sox2/locus.json``,
written by ``tools/calibration/sox2-locus/build_reference.py``.

What is taken from data: where the elements and CTCF sites are and which way
each CTCF motif points. What is assumed: the polymer and extrusion mechanics
(Jusuf et al. 2026 baseline, see docs/JUSUF2026.md), how a ChIP-seq signal
becomes a capture probability, and every rate of the optional regulation
layer. Nothing here is fitted to the Sox2 data; docs/SOX2_LOCUS.md lists what
the comparison study found.
"""

import copy
import json
import math
from pathlib import Path

from .schema import (JUSUF2026, NUCLEOSOMES_PER_KB, coarse_1kb_config, jusuf2026_config, jusuf2026_ep_mode,
                     jusuf2026_ep_rule)

REFERENCES = Path(__file__).resolve().parents[1] / "references"
SOX2_LOCUS_FILE = REFERENCES / "sox2" / "locus.json"

# Jusuf et al. 2026 Supplementary Information: 550 bp/s per motor subunit.
EXTRUSION_KB_PER_S = 0.55
# Capture probability of a CTCF peak: maximum x s / (s + half), where s is the
# peak's ChIP-seq signal over the genome-wide median peak signal. An assumption
# with two adjustable numbers; the comparison study varies them.
CTCF_MAX_CAPTURE = 0.95
CTCF_HALF_SIGNAL = 1.0


def sox2_annotation(path=None):
    """The Sox2 locus annotation as a dictionary (read-only data)."""
    with Path(path or SOX2_LOCUS_FILE).open(encoding="utf-8") as handle:
        return json.load(handle)


def bead_of(annotation, position):
    """Bead that holds a genomic coordinate of the annotated window."""
    start, end = annotation["window"]
    if not start <= position < end:
        raise ValueError(f"Position {position} lies outside the window {start}-{end}.")
    return int((position - start) // annotation["bp_per_bead"])


def ctcf_barriers(annotation, *, max_capture=CTCF_MAX_CAPTURE, half_signal=CTCF_HALF_SIGNAL):
    """Directional barriers from the oriented CTCF peaks.

    A motif on the plus strand stalls legs that move left (it is a left loop
    anchor); a motif on the minus strand stalls legs that move right. Peaks
    without a motif above the stated score are left out. Peaks that share a
    bead and a direction combine as independent chances.
    """
    passing = {}
    for site in annotation["ctcf"]["sites"]:
        if site["motif_strand"] is None:
            continue
        signal = float(site["signal_over_median"])
        capture = max_capture * signal / (signal + half_signal)
        key = (bead_of(annotation, site["motif_start"]), "left" if site["motif_strand"] == "+" else "right")
        passing[key] = passing.get(key, 1.0) * (1.0 - capture)
    return [{"bead": bead, "direction": direction, "stall_probability": round(1.0 - miss, 4)}
            for (bead, direction), miss in sorted(passing.items())]


def _element(annotation, identifier):
    return next(e for e in annotation["elements"] if e["id"] == identifier)


def _element_beads(annotation, identifier):
    element = _element(annotation, identifier)
    return bead_of(annotation, element["start"]), bead_of(annotation, element["end"] - 1)


def sox2_locus_config(*, extrusion=True, ep_attraction=False, regulation=False, seconds_per_unit=None,
                      time_compression=1.0, max_capture=CTCF_MAX_CAPTURE, half_signal=CTCF_HALF_SIGNAL,
                      flank_kb=0, annotation=None):
    """The Sox2 locus at 1 kb per bead (2,000 beads).

    extrusion: cohesin at the Jusuf 2026 density (one per 240 kb) and
        processivity (150 kb per leg), stalled by the oriented CTCF peaks.
    ep_attraction: a well between the Sox2 promoter bead and the two SCR
        elements, the baseline model's stand-in for enhancer-promoter affinity.
        ``True`` or ``"published"`` is the 3 kT pair minimum of the source model,
        ``"capped"`` the depth below the soft core's collapse limit
        (``schema.jusuf2026_ep_rule``).
    regulation: the explicit layer of the 1 kb working model (Sox2-like factor,
        p300, nucleosome sites, one transcribed gene) placed on the real
        elements. Its rates are the illustrative ones of ``coarse_1kb``.
    seconds_per_unit: when given, legs move at 550 bp/s in that clock; when
        absent, the baseline preset's reduced speed is kept.
    time_compression: multiplies leg speed and unloading together (processivity
        unchanged), for short exploratory runs. 1 is the physical ratio.
    flank_kb: plain chromatin added on each side of the annotated window, on the
        same chain and in the same sphere (which grows to keep the density):
        extruders load there, but no CTCF site or element is placed. It stands
        in for the neighbouring chromosome, not for its real features. The
        annotated window then starts at bead ``flank_kb``; 1,000 reaches the
        engine's limit of 4,000 beads.
    """
    annotation = annotation or sox2_annotation()
    window = (annotation["window"][1] - annotation["window"][0]) // annotation["bp_per_bead"]
    if annotation["bp_per_bead"] != 1000:
        raise ValueError("The Sox2 locus model is defined at 1 kb per bead.")
    flank = int(flank_kb)
    if flank < 0:
        raise ValueError("flank_kb cannot be negative.")
    config = jusuf2026_config(0, window + 2 * flank, cohesin=extrusion, ep_attraction=False)
    chrom = config["chromatin"]
    config["name"] = "Sox2 locus · mouse ES cells · 2 Mb at 1 kb" + (
        f" inside {(window + 2 * flank) / 1000:g} Mb" if flank else "")
    config["marks"], chrom["initial_marks"] = [], []
    chrom.pop("state_interactions", None)
    chrom["barriers"] = [dict(barrier, bead=barrier["bead"] + flank) for barrier in
                         ctcf_barriers(annotation, max_capture=max_capture, half_signal=half_signal)] if extrusion else []
    if extrusion:
        legs = JUSUF2026["processivity_kb"] // 2                      # beads per leg at 1 kb
        speed = config["cohesin"]["step_rate"] if seconds_per_unit is None \
            else EXTRUSION_KB_PER_S * float(seconds_per_unit)
        speed *= float(time_compression)
        config["cohesin"].update(step_rate=speed, off_rate=speed / legs)

    promoter = flank + bead_of(annotation, _element(annotation, "Sox2")["start"])
    enhancers = [tuple(flank + bead for bead in _element_beads(annotation, name)) for name in ("SRR107", "SRR111")]
    mode = jusuf2026_ep_mode(ep_attraction)
    if mode:
        config["marks"].append({"id": "EP", "name": "Enhancer/promoter element (sticky)", "color": "#d6a34a",
                                "decay_rate": 0.0, "spread_rate": 0.0, "contact_radius": 1.25})
        chrom["initial_marks"] += [{"start": a, "end": b, "mark": "EP"} for a, b in [(promoter, promoter)] + enhancers]
        chrom["state_interactions"] = [jusuf2026_ep_rule(mode, bond_length=chrom["bond_length"], repulsion=chrom["repulsion"])]
    if regulation:
        _add_regulation(config, annotation, promoter, enhancers, flank)
    return config


def _add_regulation(config, annotation, promoter, enhancers, flank=0):
    """Place the working model's explicit regulation on the Sox2 elements."""
    template = coarse_1kb_config()
    chrom = config["chromatin"]
    gene_start, gene_end = (flank + bead for bead in _element_beads(annotation, "Sox2"))
    chrom["nucleosomes_per_bead"] = NUCLEOSOMES_PER_KB
    chrom["state_interaction_combination"] = "sum"
    config["marks"] += [copy.deepcopy(m) for m in template["marks"] if m["id"] == "H3K27ac"]
    regions = [("promoter", "Sox2 promoter", promoter, promoter)]
    regions += [("enhancer", name, a, b) for name, (a, b) in zip(("SRR107", "SRR111"), enhancers)]
    chrom["initial_marks"] += [{"start": a, "end": b, "mark": "H3K27ac"} for _, _, a, b in regions]
    chrom["nucleosomes"] = dict(template["chromatin"]["nucleosomes"],
                                initial_regions=[{"start": a, "end": b, "occupied": False} for _, _, a, b in regions])
    gene = dict(template["genes"][0], id="sox2", name="Sox2", start=gene_start, end=max(gene_end, gene_start + 1),
                repressive_mark=None)
    config["genes"] = [gene]
    region_template = template["regulatory_regions"][0]
    config["regulatory_regions"] = [
        dict(region_template, id="sox2_" + name.split()[-1].lower(), name=name, kind=kind, start=a, end=b,
             target_gene="sox2", color="#d6a34a" if kind == "promoter" else "#648dc2")
        for kind, name, a, b in regions]
    proteins = {p["id"]: copy.deepcopy(p) for p in template["proteins"]}
    for protein in proteins.values():                 # no H3K9me3 domain is annotated at this locus yet
        protein["chromatin_affinity"].pop("H3K9me3", None)
    table = proteins["activator"].get("bead_rate_table")
    if table and "H3K9me3" in table["kinds"]:
        proteins["activator"].pop("bead_rate_table")  # the table's classes need the H3K9me3 kind
    config["proteins"] = [proteins["activator"], proteins["p300"]]
    config["interactions"] = [i for i in copy.deepcopy(template["interactions"])
                              if {i["a"], i["b"]} <= {"activator", "p300"}]
    config["transcription"] = copy.deepcopy(template["transcription"])


def sphere_radius(beads, density=JUSUF2026["volume_density"]):
    """Radius that holds this many unit beads at the given volume density."""
    return (3 * beads / (4 * math.pi * density)) ** (1 / 3)
