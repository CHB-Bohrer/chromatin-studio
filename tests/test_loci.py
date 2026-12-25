"""The Sox2 locus model and its reference files (no simulation beyond a few steps)."""

import csv

import numpy as np
import pytest

from chromatin_studio.engine import Simulation
from chromatin_studio.loci import (REFERENCES, bead_of, ctcf_barriers, sox2_annotation, sox2_locus_config)
from chromatin_studio.schema import JUSUF2026, checked_config


def test_annotation_places_sox2_and_its_enhancer():
    annotation = sox2_annotation()
    elements = {e["id"]: e for e in annotation["elements"]}
    assert annotation["assembly"].startswith("mm10") and annotation["bp_per_bead"] == 1000
    assert bead_of(annotation, elements["Sox2"]["start"]) == 1000
    # The Sox2 control region lies 105-112 kb downstream of the gene start (beads 1105-1112).
    assert bead_of(annotation, elements["SCR"]["start"]) == 1105
    assert bead_of(annotation, elements["SCR"]["end"] - 1) == 1112
    with pytest.raises(ValueError):
        bead_of(annotation, annotation["window"][1])


def test_ctcf_barriers_follow_motif_strand_and_signal():
    annotation = sox2_annotation()
    barriers = ctcf_barriers(annotation)
    oriented = [s for s in annotation["ctcf"]["sites"] if s["motif_strand"] is not None]
    assert len(barriers) <= len(oriented) and len(barriers) >= 20
    assert all(0 < b["stall_probability"] <= 0.95 for b in barriers)
    by_key = {(b["bead"], b["direction"]) for b in barriers}
    # The promoter-proximal site and the SCR site form a convergent pair around the domain.
    assert (997, "left") in by_key and (1110, "right") in by_key
    weaker = ctcf_barriers(annotation, max_capture=0.5)
    assert all(w["stall_probability"] < b["stall_probability"] for w, b in zip(weaker, barriers))
    site = max(oriented, key=lambda s: s["signal_over_median"])
    key = (bead_of(annotation, site["motif_start"]), "left" if site["motif_strand"] == "+" else "right")
    strongest = max(barriers, key=lambda b: b["stall_probability"])
    assert (strongest["bead"], strongest["direction"]) == key or strongest["stall_probability"] >= 0.8


@pytest.mark.parametrize("options", [
    {"extrusion": False}, {"extrusion": True}, {"extrusion": True, "ep_attraction": True},
    {"extrusion": True, "regulation": True}, {"extrusion": True, "ep_attraction": True, "regulation": True}])
def test_locus_configurations_are_valid_and_step(options):
    config = checked_config(sox2_locus_config(**options))
    assert config["chromatin"]["beads"] == 2000
    simulation = Simulation(config)
    simulation.step(2)
    assert np.all(np.isfinite(simulation.positions))
    assert bool(simulation.barriers) == options["extrusion"]


def test_time_compression_keeps_processivity():
    physical = sox2_locus_config(seconds_per_unit=0.0034)["cohesin"]
    fast = sox2_locus_config(seconds_per_unit=0.0034, time_compression=16)["cohesin"]
    assert physical["step_rate"] == pytest.approx(0.55 * 0.0034)
    assert fast["step_rate"] == pytest.approx(16 * physical["step_rate"])
    for cohesin in (physical, fast):
        assert cohesin["step_rate"] / cohesin["off_rate"] == pytest.approx(JUSUF2026["processivity_kb"] / 2)


def test_microc_reference_is_consistent():
    annotation = sox2_annotation()
    data = np.load(REFERENCES / "sox2" / "microc_window_1kb.npz")
    i, j = data["i"].astype(int), data["j"].astype(int)
    assert data["weight"].size == 2000 and np.all(i <= j) and j.max() < 2000
    assert np.unique(i * 2000 + j).size == i.size                       # no duplicate pixels
    assert int(data["count"].sum()) == annotation["microc"]["window_contacts"]
    with (REFERENCES / "sox2" / "microc_ps_1kb.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [int(r["separation_kb"]) for r in rows] == list(range(len(rows))) and len(rows) == 2001
    frequency = np.array([float(r["balanced_frequency"]) for r in rows[1:501]])
    assert np.all(np.isfinite(frequency)) and frequency[0] > frequency[9] > frequency[99] > frequency[499]
