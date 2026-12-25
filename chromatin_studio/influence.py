"""Influence readout: what a change in one region does to every other region.

The question "how do regions of a chromosome influence each other" becomes a
measurement here. A *perturbation* changes one region A (remove a CTCF site,
set or erase a mark, open or close nucleosomes, silence a gene, switch off an
enhancer). The *influence* of A on a region B is the change in B's state
between a perturbed run and an unperturbed one:

    influence(A -> B, observable) = <observable at B | perturbed> - <observable at B | baseline>

One row of the influence matrix is one perturbation; one column is one genomic
bin (or one gene); there is one matrix per observable (contacts with A, spatial
distance to A, compaction, marks, bound factors, nucleosome occupancy, cohesin,
transcription).

How the difference is kept from being noise
-------------------------------------------
Each replicate runs the baseline model for a burn-in, then *forks* it: every
arm starts from the same coordinates, bonds, marks and random-stream state.

* The ``baseline`` arm simply continues.
* Each perturbed arm applies its change at the fork and continues with the
  same thermal noise: bead k receives the same random kick at step n in every
  arm (the noise comes from a stream of its own, see ``PairedSimulation``).
  Until the perturbation's effect reaches a bead, that bead moves identically
  in both arms, so the early difference is the causal response and it can be
  watched spreading. The dynamics are chaotic, so arms drift apart over tens to
  hundreds of time units; after that a pair is two independent samples of the
  same starting conformation.
* The ``null`` arm receives no perturbation, only a 1e-9 displacement and a
  new reaction stream. Its difference from the baseline is what chaos and
  reaction noise alone produce: the noise floor of the paired design.

Effects are averaged over replicates (independent seeds); the reported error
is the standard error of the paired differences, with a t-test per entry and a
Benjamini-Hochberg false-discovery rate over each matrix.

Scope
-----
Everything is in the model's reduced units. An influence value is a property
of the configured model, not a measurement of a cell: it is only as good as
the model's rates, and it inherits the engine's operator splitting. A
perturbation applied at the fork is a step change at one time; ``hold`` keeps a
mark or occupancy state clamped. Reading observables never draws from a
simulation's random streams. Forks are deep copies and never touch the
simulation they were copied from.
"""

from __future__ import annotations

import copy
import json
import math
import multiprocessing
import os
from pathlib import Path
import time

import numpy as np
from scipy import stats
from scipy.spatial import cKDTree

from .engine import Simulation
from .schema import checked_config

__all__ = ["PairedSimulation", "fork", "apply_perturbation", "scan_perturbations", "normalize_spec",
           "run_replicate", "analyze_replicates", "run", "analyze", "DEFAULT_SPEC", "PERTURBATION_KINDS"]

FORMAT = 1
NULL_ARM = "null"
BASELINE_ARM = "baseline"

DEFAULT_SPEC = {
    "bin_beads": 20,             # genomic bin of the readout, in beads
    "contact_radius": 1.5,       # bead pairs closer than this are in contact (model length units)
    "min_separation": 2,         # contacts need at least this many beads between the partners
    "burn_in_steps": 2000,       # baseline steps before the fork
    "steps": 4000,               # steps after the fork (the measurement)
    "sample_every": 20,          # steps between two samples of every arm
    "windows": 4,                # equal time windows of the measurement, for the response over time
    "effect_windows": None,      # [first, last) windows averaged into the matrix; None = all
    "replicates": 4,
    "sample_unit": "replicate",  # "replicate": one value per replicate; "window": one per effect window of each
                                 # replicate (only when a window is much longer than the model's memory)
    "seed": 1,
    "mechanics": True,           # False: frozen coordinates, reactions only (1D mechanisms)
    "reaction_interval": None,   # reaction interval when mechanics is False (None = simulation.dt)
    "null": "twin",              # "twin", "independent" or "none"
    "kick": 1e-9,                # displacement that separates the twin null from the baseline
    "fdr": 0.1,
    "watch_pairs": [],           # [{"id", "a": [start, end], "b": [start, end]}]: contacts between two regions
    "perturbations": [],
}

# kind -> (required keys, optional keys)
PERTURBATION_KINDS = {
    "remove_barrier": ({"bead"}, set()),
    "add_barrier": ({"bead", "direction"}, {"stall_probability"}),
    "set_mark": ({"start", "end", "mark", "value"}, {"hold"}),
    "set_occupancy": ({"start", "end", "occupied"}, {"hold"}),
    "gene": ({"gene", "set"}, set()),
    "region": ({"region"}, {"enabled", "set"}),
    "protein": ({"species", "set"}, set()),
    "cohesin": ({"set"}, {"start", "end"}),
}
_GENE_KEYS = {"on_rate", "off_rate", "initiation_rate", "elongation_rate", "processing_rate", "rna_decay_rate"}
_PROTEIN_KEYS = {"on_rate", "off_rate", "catalytic_rate"}
_COHESIN_KEYS = {"step_rate", "off_rate", "count"}
_REGION_KEYS = {"activation_gain", "initiation_gain", "coactivator_gain", "contact_radius",
                "tf_affinity_multiplier", "tf_release_multiplier"}


class PairedSimulation(Simulation):
    """The reference engine with thermal noise on a stream of its own.

    The plain engine draws thermal noise and reaction outcomes from one
    stream, so the first extra reaction draw in one arm would change the
    thermal noise of every bead from then on. Here ``noise_rng`` supplies the
    Brownian displacements and ``rng`` everything else. Two forks with the same
    ``noise_rng`` state therefore share their thermal noise bead by bead and
    step by step, whatever their reactions do. Setting ``noise_rng = rng``
    reproduces the plain engine exactly (tested).

    Trajectories are statistically equivalent to the plain engine's, not
    identical for the same seed. Thermal noise of released RNA particles still
    comes from ``rng``.
    """

    def __init__(self, config, noise_seed=None):
        super().__init__(config)
        seed = int(config.get("seed", 0)) if noise_seed is None else int(noise_seed)
        self.noise_rng = np.random.default_rng([seed, 0x7E12])
        self._contact_reuse = None

    def _chromatin_contact_state(self):
        # The engine evaluates the mark attraction twice at the same coordinates in every step:
        # once for the stability bound and once for the first force. The first result is reused
        # for the second call (same positions, same marks), which changes nothing but the cost.
        if self._contact_reuse == "fill":
            self._contact_state = super()._chromatin_contact_state()
            self._contact_reuse = "use"
            return self._contact_state
        if self._contact_reuse == "use":
            self._contact_reuse = None
            return self._contact_state
        return super()._chromatin_contact_state()

    def _brownian_move(self):
        self._contact_reuse = "fill" if self.chrom.get("state_interactions") else None
        subdivisions = self.integration_substeps()
        self.last_substeps = subdivisions
        dt = self.dt / subdivisions
        noise = np.sqrt(2 * self.diffusion * dt)[:, None]
        for _ in range(subdivisions):
            force = self.get_forces()
            self._contact_reuse = None
            proposal = (self.positions + self.diffusion[:, None] * force * dt
                        + noise * self.noise_rng.normal(size=self.positions.shape))
            self.validate_positions(proposal)
            self.positions[:] = proposal
        self._contact_state = None


def fork(sim, *, noise_seed=None, reaction_seed=None, kick=0.0, kick_seed=0):
    """An independent deep copy of ``sim`` that continues the same trajectory.

    With no arguments the copy replays exactly what ``sim`` would do next.
    ``noise_seed`` / ``reaction_seed`` replace the thermal or reaction stream;
    ``kick`` displaces every particle by a Gaussian of that size, drawn from a
    generator that belongs to neither model stream.
    """
    clone = copy.deepcopy(sim)
    # The engine keys captured cohesin legs by the identity of their pair
    # list; a deep copy has new identities, so the keys are rebuilt.
    if getattr(clone, "_stall_checks", None):
        clone._stall_checks = {(id(entry[0]), key[1]): entry for key, entry in clone._stall_checks.items()}
    if noise_seed is not None:
        if not hasattr(clone, "noise_rng"):
            raise ValueError("Only a PairedSimulation has a separate thermal-noise stream.")
        clone.noise_rng = np.random.default_rng([int(noise_seed), 0x7E12])
    if reaction_seed is not None:
        clone.rng = np.random.default_rng([int(reaction_seed), 0x5EAC])
    if kick:
        clone.positions += float(kick) * np.random.default_rng([int(kick_seed), 0x1C1C]).normal(size=clone.positions.shape)
    return clone


# --------------------------------------------------------------------------- perturbations
def _check_interval(perturbation, n):
    start, end = int(perturbation["start"]), int(perturbation["end"])
    if not 0 <= start <= end < n:
        raise ValueError(f"Perturbation {perturbation.get('id')!r}: interval [{start}, {end}] is outside the chain.")
    return start, end


def perturbation_source(config, perturbation):
    """Bead interval [start, end] that the perturbation changes (its region A)."""
    kind = perturbation["kind"]
    n = int(config["chromatin"]["beads"])
    if kind in ("remove_barrier", "add_barrier"):
        bead = int(perturbation["bead"])
        if not 0 <= bead < n:
            raise ValueError(f"Perturbation {perturbation.get('id')!r}: bead {bead} is outside the chain.")
        return bead, bead
    if kind in ("set_mark", "set_occupancy"):
        return _check_interval(perturbation, n)
    if kind == "gene":
        for gene in config.get("genes", []):
            if gene["id"] == perturbation["gene"]:
                return int(gene["start"]), int(gene["end"])
        raise ValueError(f"Perturbation {perturbation.get('id')!r}: unknown gene {perturbation['gene']!r}.")
    if kind == "region":
        for region in config.get("regulatory_regions", []):
            if region["id"] == perturbation["region"]:
                return int(region["start"]), int(region["end"])
        raise ValueError(f"Perturbation {perturbation.get('id')!r}: unknown regulatory region {perturbation['region']!r}.")
    if kind in ("protein", "cohesin"):
        # No single locus: a species-wide or genome-wide change. An optional
        # interval names the region the question is about.
        if "start" in perturbation and "end" in perturbation:
            return _check_interval(perturbation, n)
        return 0, n - 1
    raise ValueError(f"Unknown perturbation kind: {kind!r}")


def _normalize_perturbation(config, perturbation, index):
    if not isinstance(perturbation, dict) or perturbation.get("kind") not in PERTURBATION_KINDS:
        raise ValueError(f"Perturbation {index}: 'kind' must be one of {', '.join(sorted(PERTURBATION_KINDS))}.")
    required, optional = PERTURBATION_KINDS[perturbation["kind"]]
    keys = set(perturbation) - {"id", "kind", "label"}
    if required - keys:
        raise ValueError(f"Perturbation {index} ({perturbation['kind']}): missing {', '.join(sorted(required - keys))}.")
    if keys - required - optional:
        raise ValueError(f"Perturbation {index} ({perturbation['kind']}): unknown keys {', '.join(sorted(keys - required - optional))}.")
    value = copy.deepcopy(perturbation)
    value.setdefault("id", f"p{index}")
    if value["id"] in (BASELINE_ARM, NULL_ARM):
        raise ValueError(f"Perturbation id {value['id']!r} is reserved.")
    kind = value["kind"]
    allowed = {"gene": _GENE_KEYS, "protein": _PROTEIN_KEYS, "cohesin": _COHESIN_KEYS, "region": _REGION_KEYS}.get(kind)
    if allowed is not None and "set" in value:
        if not isinstance(value["set"], dict) or not value["set"] or set(value["set"]) - allowed:
            raise ValueError(f"Perturbation {value['id']!r}: 'set' may change only {', '.join(sorted(allowed))}.")
        for key, number in value["set"].items():
            if isinstance(number, bool) or not isinstance(number, (int, float)) or not math.isfinite(number) or number < 0:
                raise ValueError(f"Perturbation {value['id']!r}: {key} must be a nonnegative number.")
    if kind == "region" and "enabled" not in value and "set" not in value:
        raise ValueError(f"Perturbation {value['id']!r}: give 'enabled' or 'set'.")
    if kind == "set_mark" and value["mark"] not in {m["id"] for m in config.get("marks", [])}:
        raise ValueError(f"Perturbation {value['id']!r}: unknown mark {value['mark']!r}.")
    if kind == "set_occupancy" and not config["chromatin"].get("nucleosomes", {}).get("enabled"):
        raise ValueError(f"Perturbation {value['id']!r}: the model has no nucleosome occupancy.")
    if kind == "protein" and value["species"] not in {p["id"] for p in config.get("proteins", [])}:
        raise ValueError(f"Perturbation {value['id']!r}: unknown protein species {value['species']!r}.")
    if kind == "add_barrier" and value["direction"] not in ("left", "right", "both"):
        raise ValueError(f"Perturbation {value['id']!r}: direction must be left, right or both.")
    start, end = perturbation_source(config, value)
    value["source"] = [start, end]
    value.setdefault("label", _default_label(value))
    return value


def _default_label(p):
    kind = p["kind"]
    if kind == "remove_barrier":
        return f"remove CTCF site at bead {p['bead']}"
    if kind == "add_barrier":
        return f"add CTCF site at bead {p['bead']}"
    if kind == "set_mark":
        return f"{'set' if p['value'] else 'erase'} {p['mark']} on {p['start']}-{p['end']}"
    if kind == "set_occupancy":
        return f"{'close' if p['occupied'] else 'open'} nucleosomes on {p['start']}-{p['end']}"
    if kind == "gene":
        return f"gene {p['gene']}: " + ", ".join(f"{k}={v}" for k, v in p["set"].items())
    if kind == "region":
        if "enabled" in p:
            return f"{'enable' if p['enabled'] else 'disable'} region {p['region']}"
        return f"region {p['region']}: " + ", ".join(f"{k}={v}" for k, v in p["set"].items())
    if kind == "protein":
        return f"protein {p['species']}: " + ", ".join(f"{k}={v}" for k, v in p["set"].items())
    return "cohesin: " + ", ".join(f"{k}={v}" for k, v in p["set"].items())


def _reapply_state(sim, p):
    if p["kind"] == "set_mark":
        sim.marks[p["mark"]][sim._site_slice(p["start"], p["end"])] = bool(p["value"])
        if sim.nucleosomes_enabled and p["value"]:
            sim._clear_vacant_marks()
    elif p["kind"] == "set_occupancy":
        sim.nucleosome_occupied[sim._site_slice(p["start"], p["end"])] = bool(p["occupied"])
        sim._clear_vacant_marks()


def apply_perturbation(sim, perturbation):
    """Change a (forked) simulation in place. Never call this on a run you want to keep.

    The change is made to the live tables the engine reads and to the
    simulation's stored configuration, so a later export describes the
    perturbed model. For every kind, the static tables after the call equal
    those of a simulation built from the perturbed configuration (tested).
    """
    p = perturbation
    kind = p["kind"]
    if kind == "remove_barrier":
        bead = int(p["bead"])
        sim.barriers.pop(bead, None)
        for key in [key for key in sim.barrier_stall if key[0] == bead]:
            del sim.barrier_stall[key]
        # Legs held at this site are free to move again.
        sim._stall_checks = {key: entry for key, entry in sim._stall_checks.items() if entry[1] != bead}
        for chromatin in (sim.chrom, sim.config["chromatin"]):
            chromatin["barriers"] = [b for b in chromatin.get("barriers", []) if int(b["bead"]) != bead]
    elif kind == "add_barrier":
        bead, direction = int(p["bead"]), p["direction"]
        probability = float(p.get("stall_probability", 1.0))
        sim.barriers.setdefault(bead, set()).add(direction)
        for one in (("left", "right") if direction == "both" else (direction,)):
            sim.barrier_stall[(bead, one)] = probability
        record = {"bead": bead, "direction": direction}
        if "stall_probability" in p:
            record["stall_probability"] = probability
        for chromatin in (sim.chrom, sim.config["chromatin"]):
            chromatin.setdefault("barriers", []).append(dict(record))
    elif kind in ("set_mark", "set_occupancy"):
        _reapply_state(sim, p)
    elif kind == "gene":
        for gene in sim.genes:
            if gene["config"]["id"] == p["gene"]:
                gene["config"].update(p["set"])
        for gene in sim.config.get("genes", []):
            if gene["id"] == p["gene"]:
                gene.update(p["set"])
    elif kind == "protein":
        sim.species[p["species"]].update(p["set"])
        for protein in sim.config.get("proteins", []):
            if protein["id"] == p["species"]:
                protein.update(p["set"])
    elif kind == "cohesin":
        sim.cohesin_config.update(p["set"])
        sim.config.setdefault("cohesin", {}).update(p["set"])
        if "count" in p["set"]:
            del sim.cohesin[int(p["set"]["count"]):]
    elif kind == "region":
        changes = dict(p.get("set", {}))
        if "enabled" in p:
            changes["enabled"] = bool(p["enabled"])
        for region in sim.config.get("regulatory_regions", []):
            if region["id"] == p["region"]:
                region.update(changes)
        # The region tables (which regions are enabled, per-bead TF affinity
        # and release factors) are derived in the constructor; take them from
        # a simulation built from the perturbed configuration.
        fresh = Simulation(copy.deepcopy(sim.config))
        for name in ("regulatory_regions", "_enabled_regions", "_regions_by_gene",
                     "_region_affinity_multipliers", "_region_release_multipliers"):
            setattr(sim, name, getattr(fresh, name))
    else:
        raise ValueError(f"Unknown perturbation kind: {kind!r}")
    return sim


def scan_perturbations(config, kind, *, hold=True, width=None, mark=None):
    """Ready-made perturbation lists that tile a model.

    ``ctcf``: remove each barrier site in turn. ``regions``: disable each
    regulatory region. ``genes``: silence each gene (no activation, no
    initiation). ``mark_domains``: erase each contiguous initial mark domain.
    ``tile``: set ``mark`` on consecutive windows of ``width`` beads.
    """
    chrom = config["chromatin"]
    if kind == "ctcf":
        beads = sorted({int(b["bead"]) for b in chrom.get("barriers", [])})
        return [{"id": f"ctcf_{bead}", "kind": "remove_barrier", "bead": bead} for bead in beads]
    if kind == "regions":
        return [{"id": f"off_{r['id']}", "kind": "region", "region": r["id"], "enabled": False}
                for r in config.get("regulatory_regions", []) if r.get("enabled", True)]
    if kind == "genes":
        return [{"id": f"silence_{g['id']}", "kind": "gene", "gene": g["id"],
                 "set": {"on_rate": 0.0, "initiation_rate": 0.0}} for g in config.get("genes", [])]
    if kind == "mark_domains":
        result = []
        for index, region in enumerate(chrom.get("initial_marks", [])):
            if mark is not None and region["mark"] != mark:
                continue
            result.append({"id": f"erase_{region['mark']}_{region['start']}", "kind": "set_mark",
                           "start": int(region["start"]), "end": int(region["end"]), "mark": region["mark"],
                           "value": False, "hold": bool(hold)})
        return result
    if kind == "tile":
        if mark is None or not width:
            raise ValueError("A tile scan needs a mark and a width.")
        n = int(chrom["beads"])
        return [{"id": f"{mark}_{start}", "kind": "set_mark", "start": start, "end": min(n, start + int(width)) - 1,
                 "mark": mark, "value": True, "hold": bool(hold)} for start in range(0, n, int(width))]
    raise ValueError("scan kind must be ctcf, regions, genes, mark_domains or tile.")


def normalize_spec(config, spec=None):
    """Fill defaults and validate an influence specification against a model."""
    supplied = dict(spec or {})
    unknown = set(supplied) - set(DEFAULT_SPEC)
    if unknown:
        raise ValueError("Unknown influence options: " + ", ".join(sorted(unknown)))
    value = copy.deepcopy(DEFAULT_SPEC)
    value.update(copy.deepcopy(supplied))
    n = int(config["chromatin"]["beads"])

    def integer(name, low, high):
        number = value[name]
        if isinstance(number, bool) or not isinstance(number, int) or not low <= number <= high:
            raise ValueError(f"{name} must be an integer between {low} and {high}.")

    integer("bin_beads", 1, n)
    integer("min_separation", 1, n)
    integer("burn_in_steps", 0, 10**9)
    integer("steps", 1, 10**9)
    integer("sample_every", 1, 10**7)
    integer("windows", 1, 1000)
    integer("replicates", 1, 10000)
    integer("seed", 0, 2**32 - 1)
    if value["steps"] // value["sample_every"] < value["windows"]:
        raise ValueError("The measurement needs at least one sample per window: raise steps or lower sample_every/windows.")
    for name in ("contact_radius", "kick", "fdr"):
        number = value[name]
        if isinstance(number, bool) or not isinstance(number, (int, float)) or not math.isfinite(number) or number <= 0:
            raise ValueError(f"{name} must be a positive number.")
    if value["sample_unit"] not in ("replicate", "window"):
        raise ValueError("sample_unit must be replicate or window.")
    if value["null"] not in ("twin", "independent", "none"):
        raise ValueError("null must be twin, independent or none.")
    if not isinstance(value["mechanics"], bool):
        raise ValueError("mechanics must be true or false.")
    if value["reaction_interval"] is not None and (not isinstance(value["reaction_interval"], (int, float))
                                                   or not value["reaction_interval"] > 0):
        raise ValueError("reaction_interval must be a positive number or null.")
    if value["effect_windows"] is not None:
        first, last = value["effect_windows"]
        if not 0 <= first < last <= value["windows"]:
            raise ValueError("effect_windows must be [first, last) inside the number of windows.")
    if not isinstance(value["watch_pairs"], list):
        raise ValueError("watch_pairs must be a list.")
    watched = []
    for index, pair in enumerate(value["watch_pairs"]):
        if not isinstance(pair, dict) or set(pair) - {"id", "a", "b"} or "a" not in pair or "b" not in pair:
            raise ValueError(f"watch_pairs[{index}] must be {{id, a: [start, end], b: [start, end]}}.")
        record = {"id": str(pair.get("id", f"pair{index}"))}
        for side in ("a", "b"):
            start, end = (int(v) for v in pair[side])
            if not 0 <= start <= end < n:
                raise ValueError(f"watch_pairs[{index}].{side} is outside the chain.")
            record[side] = [start, end]
        watched.append(record)
    if len({pair["id"] for pair in watched}) != len(watched):
        raise ValueError("watch_pairs ids must be unique.")
    value["watch_pairs"] = watched
    if not isinstance(value["perturbations"], list) or not value["perturbations"]:
        raise ValueError("Give at least one perturbation (or use scan_perturbations).")
    value["perturbations"] = [_normalize_perturbation(config, p, i) for i, p in enumerate(value["perturbations"])]
    identifiers = [p["id"] for p in value["perturbations"]]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("Perturbation ids must be unique.")
    return value


# --------------------------------------------------------------------------- observables
class _Bins:
    def __init__(self, n, width):
        self.n, self.width = int(n), int(width)
        self.count = int(math.ceil(self.n / self.width))
        self.label = np.arange(self.n) // self.width
        self.size = np.bincount(self.label, minlength=self.count).astype(float)
        self.centers = np.array([(start + min(self.n, start + self.width) - 1) / 2.0
                                 for start in range(0, self.n, self.width)])

    def mean(self, per_bead):
        return np.bincount(self.label, weights=np.asarray(per_bead, dtype=float), minlength=self.count) / self.size

    def sum(self, per_bead):
        return np.bincount(self.label, weights=np.asarray(per_bead, dtype=float), minlength=self.count)

    def of(self, start, end):
        return np.arange(int(start) // self.width, int(end) // self.width + 1)


def _sample(sim, bins, spec):
    """One read-only sample of every per-bin and per-gene observable."""
    n = sim.n_chromatin
    x = sim.positions[:n]
    out = {}
    for key in sim.marks:
        out["mark:" + key] = bins.mean(sim.bead_mark_fraction(key))
    if sim.nucleosomes_enabled:
        out["occupancy"] = bins.mean(sim.bead_occupied_fraction())
    if sim.species:
        bound = {key: np.zeros(n) for key in sim.species}
        for bond in sim.bindings:
            if bond["kind"] == "chromatin":
                bound[sim._particle_info[bond["b"]]["species"]][bond["a"]] += 1
        for key, values in bound.items():
            out["bound:" + key] = bins.sum(values)
    if sim.cohesin_config.get("enabled"):
        legs = np.zeros(n)
        cover = np.zeros(n + 1)
        for left, right in sim.cohesin:
            legs[left] += 1
            legs[right] += 1
            cover[left] += 1
            cover[right + 1] -= 1
        out["cohesin_legs"] = bins.sum(legs)
        out["loop_coverage"] = bins.mean(np.cumsum(cover)[:n])
    matrices = {}
    if spec["mechanics"]:
        out["radial_position"] = bins.mean(np.linalg.norm(x, axis=1))
        pairs = cKDTree(x).query_pairs(float(spec["contact_radius"]), output_type="ndarray")
        contact = np.zeros((bins.count, bins.count))
        if pairs.size:
            pairs = pairs[np.abs(pairs[:, 1] - pairs[:, 0]) >= spec["min_separation"]]
            a, b = bins.label[pairs[:, 0]], bins.label[pairs[:, 1]]
            np.add.at(contact, (a, b), 1.0)
            np.add.at(contact, (b, a), 1.0)
        matrices["contact"] = contact
        out["contact_degree"] = contact.sum(axis=1) / bins.size
        centroid = np.stack([bins.mean(x[:, d]) for d in range(3)], axis=1)
        delta = centroid[:, None, :] - centroid[None, :, :]
        matrices["distance"] = np.sqrt(np.einsum("ijk,ijk->ij", delta, delta))
        # Size of each bin: root-mean-square distance of its beads from the bin centroid.
        spread = np.einsum("ij,ij->i", x - centroid[bins.label], x - centroid[bins.label])
        out["bin_radius"] = np.sqrt(bins.mean(spread))
    pairs_out = {}
    if spec["mechanics"] and spec["watch_pairs"]:
        contacts, distances = [], []
        for pair in spec["watch_pairs"]:
            a = x[pair["a"][0]:pair["a"][1] + 1]
            b = x[pair["b"][0]:pair["b"][1] + 1]
            delta = a[:, None, :] - b[None, :, :]
            contacts.append(float(np.count_nonzero(np.einsum("ijk,ijk->ij", delta, delta) < spec["contact_radius"] ** 2)))
            distances.append(float(np.linalg.norm(a.mean(axis=0) - b.mean(axis=0))))
        pairs_out["pair_contacts"] = np.array(contacts)
        pairs_out["pair_distance"] = np.array(distances)
    genes = {}
    if sim.genes:
        genes["on"] = np.array([float(bool(g["on"])) for g in sim.genes])
        genes["nascent"] = np.array([float(len(g["polymerases"])) for g in sim.genes])
        genes["unprocessed"] = np.array([float(g["unprocessed"]) for g in sim.genes])
        genes["mature"] = np.array([float(g["mature"]) for g in sim.genes])
    return out, matrices, genes, pairs_out


class _Accumulator:
    """Time averages of one arm, per window."""

    def __init__(self, windows):
        self.windows = windows
        self.count = np.zeros(windows)
        self.bins, self.matrices, self.genes, self.pairs = {}, {}, {}, {}

    def add(self, window, sample):
        bins, matrices, genes, pairs = sample
        self.count[window] += 1
        for store, values in ((self.bins, bins), (self.matrices, matrices), (self.genes, genes), (self.pairs, pairs)):
            for key, array in values.items():
                if key not in store:
                    store[key] = np.zeros((self.windows,) + array.shape)
                store[key][window] += array

    def mean(self, store):
        shape = lambda array: self.count.reshape((-1,) + (1,) * (array.ndim - 1))
        return {key: array / np.maximum(shape(array), 1) for key, array in store.items()}


def _advance(sim, steps, spec, held):
    interval = spec["reaction_interval"]
    if spec["mechanics"] and not held:
        sim.step(steps)
        return
    for _ in range(int(steps)):
        if spec["mechanics"]:
            sim.step(1)
        else:
            dt = sim.dt if interval is None else float(interval)
            sim.advance_reactions(dt)
            sim.advance_bookkeeping(dt)
        for p in held:
            _reapply_state(sim, p)


def run_replicate(config, spec, replicate=0, *, progress=None):
    """One replicate: burn-in, fork into arms, measure. Returns JSON-serializable averages.

    ``spec`` must come from ``normalize_spec``. The replicate's model seed is
    ``spec["seed"] + replicate``; every arm of the replicate starts from the
    same state.
    """
    config = checked_config(copy.deepcopy(config))
    seed = int(spec["seed"]) + int(replicate)
    config["seed"] = seed
    started = time.monotonic()
    base = PairedSimulation(config)
    _advance(base, spec["burn_in_steps"], spec, [])
    bins = _Bins(base.n_chromatin, spec["bin_beads"])
    arms = {BASELINE_ARM: (fork(base), [])}
    if spec["null"] == "twin":
        arms[NULL_ARM] = (fork(base, reaction_seed=seed + 7919, kick=spec["kick"], kick_seed=seed), [])
    elif spec["null"] == "independent":
        arms[NULL_ARM] = (fork(base, reaction_seed=seed + 7919, noise_seed=seed + 104729), [])
    for p in spec["perturbations"]:
        arm = fork(base)
        apply_perturbation(arm, p)
        arms[p["id"]] = (arm, [p] if p.get("hold") else [])
    del base
    windows = spec["windows"]
    samples = spec["steps"] // spec["sample_every"]
    per_window = samples // windows
    accumulators = {name: _Accumulator(windows) for name in arms}
    initiated = {name: [[float(g["initiated"]) for g in sim.genes]] for name, (sim, _) in arms.items()}
    times = {name: [float(sim.time)] for name, (sim, _) in arms.items()}
    for index in range(per_window * windows):
        window = index // per_window
        for name, (sim, held) in arms.items():
            _advance(sim, spec["sample_every"], spec, held)
            accumulators[name].add(window, _sample(sim, bins, spec))
            if (index + 1) % per_window == 0:
                initiated[name].append([float(g["initiated"]) for g in sim.genes])
                times[name].append(float(sim.time))
        if progress is not None and (index + 1) % per_window == 0:
            progress({"window": window + 1, "windows": windows, "elapsed_seconds": time.monotonic() - started})
    sources = {p["id"]: bins.of(*p["source"]) for p in spec["perturbations"]}
    result = {"replicate": int(replicate), "seed": seed, "elapsed_seconds": None, "arms": {}}
    for name, accumulator in accumulators.items():
        bin_means = accumulator.mean(accumulator.bins)
        matrices = accumulator.mean(accumulator.matrices)
        gene_means = accumulator.mean(accumulator.genes)
        record = {"bins": {key: value.tolist() for key, value in bin_means.items()},
                  "genes": {key: value.tolist() for key, value in gene_means.items()},
                  "pairs": {key: value.tolist() for key, value in accumulator.mean(accumulator.pairs).items()},
                  "from": {}}
        if initiated[name][0]:
            counts, clock = np.array(initiated[name]), np.array(times[name])
            record["genes"]["initiation_rate"] = (np.diff(counts, axis=0) / np.diff(clock)[:, None]).tolist()
        wanted = sources if name in (BASELINE_ARM, NULL_ARM) else {name: sources[name]}
        for identifier, source_bins in wanted.items():
            entry = {}
            if "contact" in matrices:
                # Contacts per bead of the target bin with the source region.
                entry["contact_with_source"] = (matrices["contact"][:, source_bins, :].sum(axis=1) / bins.size).tolist()
                entry["distance_to_source"] = matrices["distance"][:, source_bins, :].mean(axis=1).tolist()
            record["from"][identifier] = entry
        result["arms"][name] = record
    sim = arms[BASELINE_ARM][0]
    result.update(elapsed_seconds=time.monotonic() - started, bins=bins.count, bin_beads=bins.width,
                  beads=sim.n_chromatin, final_time=float(sim.time), final_step=int(sim.step_count),
                  samples_per_window=int(per_window), substeps=int(sim.last_substeps))
    return result


# --------------------------------------------------------------------------- statistics
def _bh(p_values):
    """Benjamini-Hochberg q-values; NaN entries stay NaN."""
    p = np.asarray(p_values, dtype=float)
    q = np.full(p.shape, np.nan)
    finite = np.isfinite(p)
    m = int(finite.sum())
    if m == 0:
        return q
    order = np.argsort(p[finite])
    ranked = p[finite][order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    values = np.empty(m)
    values[order] = np.minimum(ranked, 1.0)
    q[finite] = values
    return q


def _paired(differences):
    """Mean, SEM, t statistic and two-sided p of paired differences (replicates on axis 0)."""
    d = np.asarray(differences, dtype=float)
    r = d.shape[0]
    mean = d.mean(axis=0)
    if r < 2:
        nan = np.full(mean.shape, np.nan)
        return mean, nan, nan, nan
    sd = d.std(axis=0, ddof=1)
    sem = sd / math.sqrt(r)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(sem > 0, mean / sem, 0.0)
    p = np.where(sem > 0, 2.0 * stats.t.sf(np.abs(t), r - 1), np.where(mean != 0, 0.0, 1.0))
    return mean, sem, t, p


def _clean(values):
    array = np.asarray(values, dtype=float)
    return [None if not math.isfinite(v) else float(v) for v in array.ravel()] if array.ndim <= 1 else \
        [_clean(row) for row in array]


def analyze_replicates(config, spec, replicates):
    """Influence matrices with errors from per-replicate results of ``run_replicate``."""
    if not replicates:
        raise ValueError("No replicate results to analyze.")
    width = int(spec["bin_beads"])
    n = int(config["chromatin"]["beads"])
    bins = _Bins(n, width)
    bp = float(config["chromatin"].get("bp_per_bead", 1))
    perturbations = spec["perturbations"]
    has_null = all(NULL_ARM in r["arms"] for r in replicates)
    r_count = len(replicates)
    unit = spec.get("sample_unit", "replicate")

    def samples(stacked):
        """Independent samples of one arm: replicate means, or every effect window of every replicate."""
        first, last = spec["effect_windows"] or (0, spec["windows"])
        part = np.asarray(stacked, dtype=float)[:, first:last]
        return part.reshape((-1,) + part.shape[2:]) if unit == "window" else part.mean(axis=1)

    def stack(arm, group, key, identifier=None):
        rows = []
        for replicate in replicates:
            record = replicate["arms"][arm]
            value = record[group][identifier][key] if identifier is not None else record[group][key]
            rows.append(np.asarray(value, dtype=float))
        return np.stack(rows)           # replicate x window x entries

    baseline = replicates[0]["arms"][BASELINE_ARM]
    bin_keys = sorted(baseline["bins"])
    gene_keys = sorted(baseline["genes"])
    pair_keys = sorted(baseline.get("pairs", {}))
    from_keys = sorted(next(iter(baseline["from"].values()), {}))
    observables = {}

    def entry(pert_stack, base_stack, null_stack):
        """Statistics of one perturbation row of one observable."""
        pert, base = samples(pert_stack), samples(base_stack)
        mean, sem, t, p = _paired(pert - base)
        record = {"delta": mean, "sem": sem, "t": t, "p": p, "baseline": base.mean(axis=0),
                  "by_window": (pert_stack - base_stack).mean(axis=0)}
        if null_stack is not None:
            null = samples(null_stack) - base
            record["null_delta"] = null.mean(axis=0)
            record["null_sd"] = null.std(axis=0, ddof=1) if len(null) > 1 else np.full(mean.shape, np.nan)
            record["null_p"] = _paired(null)[3]
        return record

    def collect(group, keys, kind):
        for key in keys:
            rows = {}
            for p in perturbations:
                identifier = p["id"] if group == "from" else None
                base = stack(BASELINE_ARM, group, key, identifier)
                pert = stack(p["id"], group, key, identifier)
                null = stack(NULL_ARM, group, key, identifier) if has_null else None
                rows[p["id"]] = entry(pert, base, null)
            p_all = np.concatenate([rows[p["id"]]["p"].ravel() for p in perturbations])
            q_all = _bh(p_all)
            offset = 0
            for p in perturbations:
                size = rows[p["id"]]["p"].size
                rows[p["id"]]["q"] = q_all[offset:offset + size].reshape(rows[p["id"]]["p"].shape)
                offset += size
            if has_null:
                # The null arm is one family per observable, tested the same way.
                first = rows[perturbations[0]["id"]]
                null_p = (np.concatenate([rows[p["id"]]["null_p"].ravel() for p in perturbations])
                          if group == "from" else first["null_p"].ravel())
                null_q = _bh(null_p)
                false_positive = int(np.nansum(null_q < spec["fdr"]))
            else:
                false_positive = None
            observables[key] = {"kind": kind, "rows": rows, "null_significant": false_positive}

    collect("bins", bin_keys, "bin")
    collect("genes", gene_keys, "gene")
    collect("pairs", pair_keys, "pair")
    collect("from", from_keys, "bin_from_source")

    # Distance profile: |delta| and signed delta against genomic distance from the source.
    report_observables = {}
    for key, record in observables.items():
        rows_out = {}
        for p in perturbations:
            row = record["rows"][p["id"]]
            out = {name: _clean(value) for name, value in row.items() if name != "by_window"}
            out["by_window"] = _clean(row["by_window"])
            significant = np.flatnonzero(np.nan_to_num(row["q"], nan=1.0) < spec["fdr"])
            out["significant"] = [int(i) for i in significant]
            if record["kind"] in ("bin", "bin_from_source"):
                center = 0.5 * (p["source"][0] + p["source"][1])
                distance = np.abs(bins.centers - center) * bp / 1000.0
                out["distance_kb"] = _clean(distance)
                reach = float(distance[significant].max()) if significant.size else None
                out["reach_kb"] = reach
            rows_out[p["id"]] = out
        report_observables[key] = {"kind": record["kind"], "rows": rows_out,
                                   "null_significant": record["null_significant"]}
    genes = [{"id": g["id"], "start": int(g["start"]), "end": int(g["end"])} for g in config.get("genes", [])]
    first, last = spec["effect_windows"] or (0, spec["windows"])
    n_samples = r_count * (last - first) if unit == "window" else r_count
    return {
        "format": FORMAT, "kind": "influence",
        "model": {"name": config.get("name"), "beads": n, "bp_per_bead": bp,
                  "nucleosomes_per_bead": int(config["chromatin"].get("nucleosomes_per_bead", 1))},
        "spec": spec, "replicates": r_count,
        "bins": {"count": bins.count, "beads": width, "centers_bead": _clean(bins.centers),
                 "centers_kb": _clean(bins.centers * bp / 1000.0)},
        "genes": genes, "watch_pairs": spec.get("watch_pairs", []),
        "perturbations": [{"id": p["id"], "label": p["label"], "kind": p["kind"], "source": p["source"]}
                          for p in perturbations],
        "observables": report_observables,
        "statistics": {"test": "one-sample t-test of paired differences across " +
                               ("effect windows of all replicates (windows are treated as independent samples)"
                                if unit == "window" else "replicates"),
                       "sample_unit": unit, "samples": int(n_samples),
                       "multiple_testing": f"Benjamini-Hochberg over all entries of one observable, FDR {spec['fdr']}",
                       "null_arm": spec["null"],
                       "note": "delta = perturbed - baseline, averaged over the effect windows and replicates; "
                               "sem = standard error over the samples; null_sd = sample SD of (null - baseline)."},
        "run": {"elapsed_seconds": float(sum(r["elapsed_seconds"] for r in replicates)),
                "final_time": replicates[0]["final_time"], "samples_per_window": replicates[0]["samples_per_window"],
                "substeps": replicates[0]["substeps"]},
        "scope": ["Reduced units. An influence value is a property of the configured model, not a measurement.",
                  "Arms of one replicate share their starting state and thermal noise; they separate by chaos within "
                  "tens to hundreds of time units. Later differences are differences between independent futures of "
                  "one starting conformation, so long-range structure needs many replicates.",
                  "A perturbation is a step change at the fork; held marks and occupancy are re-imposed every step.",
                  "Significance is per entry with a false-discovery rate; with few replicates only large effects pass."],
    }


def source_hashes():
    """SHA-256 of the files that determine an influence result."""
    import hashlib
    package = Path(__file__).parent
    return {name: hashlib.sha256((package / name).read_bytes()).hexdigest()
            for name in ("influence.py", "engine.py", "transcription.py", "schema.py", "chromatin_contacts.py")}


def _write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, allow_nan=False, indent=1), encoding="utf-8")
    os.replace(temporary, path)


def _job(arguments):
    config, spec, replicate, folder = arguments
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    target = Path(folder) / "replicates" / f"r{replicate}.json" if folder else None
    if target is not None and target.exists():
        return json.loads(target.read_text(encoding="utf-8"))
    result = run_replicate(config, spec, replicate)
    if target is not None:
        _write_json(target, result)
    return result


def run(config, spec=None, *, jobs=1, output=None):
    """Run every replicate and return the influence report.

    With ``output`` (a folder, outside the repository) the plan, each finished
    replicate and the report are written there; running again with the same
    plan keeps finished replicates, and a different plan or different source
    code is refused. These are fresh runs with recorded seeds, not restart
    checkpoints.
    """
    config = checked_config(copy.deepcopy(config))
    spec = normalize_spec(config, spec)
    plan = {"format": FORMAT, "config": config, "spec": spec, "source_sha256": source_hashes()}
    if output is not None:
        output = Path(output)
        (output / "replicates").mkdir(parents=True, exist_ok=True)
        plan_path = output / "plan.json"
        if plan_path.exists():
            previous = json.loads(plan_path.read_text(encoding="utf-8"))
            if previous.get("config") != plan["config"] or previous.get("spec") != plan["spec"]:
                raise ValueError(f"{output} already holds a different plan; choose a new output folder.")
            if previous.get("source_sha256") != plan["source_sha256"]:
                raise ValueError(f"{output} was produced by different source code; choose a new output folder.")
        else:
            _write_json(plan_path, plan)
    work = [(config, spec, replicate, None if output is None else str(output)) for replicate in range(spec["replicates"])]
    if jobs > 1 and len(work) > 1:
        with multiprocessing.get_context("spawn").Pool(min(int(jobs), len(work))) as pool:
            results = pool.map(_job, work, chunksize=1)
    else:
        results = [_job(item) for item in work]
    report = analyze_replicates(config, spec, results)
    report["source_sha256"] = plan["source_sha256"]
    if output is not None:
        _write_json(output / "report.json", report)
    return report


def analyze(output):
    """Rebuild report.json of an output folder from whatever replicates are finished."""
    output = Path(output)
    plan = json.loads((output / "plan.json").read_text(encoding="utf-8"))
    results = [json.loads(path.read_text(encoding="utf-8"))
               for path in sorted((output / "replicates").glob("r*.json"), key=lambda p: int(p.stem[1:]))]
    report = analyze_replicates(plan["config"], plan["spec"], results)
    report["source_sha256"] = plan["source_sha256"]
    current = source_hashes()
    report["changed_since_run"] = sorted(name for name in current if current[name] != plan["source_sha256"].get(name))
    report["missing_replicates"] = int(plan["spec"]["replicates"]) - len(results)
    _write_json(output / "report.json", report)
    return report


# --------------------------------------------------------------------------- command line
def _table(report, observable, limit=12):
    record = report["observables"][observable]
    lines = [f"  {observable}  (null entries passing FDR: {record['null_significant']})"]
    for p in report["perturbations"]:
        row = record["rows"][p["id"]]
        delta = np.array([np.nan if v is None else v for v in row["delta"]], dtype=float)
        sem = np.array([np.nan if v is None else v for v in row["sem"]], dtype=float)
        order = np.argsort(-np.abs(np.nan_to_num(delta / np.where(sem > 0, sem, np.inf))))[:limit]
        strongest = ", ".join(f"{int(i)}:{delta[i]:+.3g}" + ("*" if int(i) in row["significant"] else "")
                              for i in order[:5])
        reach = row.get("reach_kb")
        lines.append(f"    {p['id']:<24} significant {len(row['significant']):>3}"
                     + (f"  reach {reach:.0f} kb" if reach is not None else "") + f"  strongest {strongest}")
    return "\n".join(lines)


def main(argv=None):
    import argparse

    from .schema import preset_config

    parser = argparse.ArgumentParser(prog="python -m chromatin_studio.influence",
                                     description="Paired-run influence matrix of a model.")
    commands = parser.add_subparsers(dest="command", required=True)
    run_parser = commands.add_parser("run", help="run the paired simulations and write the report")
    run_parser.add_argument("--preset", help="preset id (for example coarse_1kb)")
    run_parser.add_argument("--config", help="model JSON file")
    run_parser.add_argument("--spec", help="influence specification JSON file")
    run_parser.add_argument("--scan", action="append", default=[],
                            help="add a ready-made scan: ctcf, regions, genes or mark_domains (repeatable)")
    run_parser.add_argument("--set", action="append", default=[], metavar="KEY=JSON", help="override one option")
    run_parser.add_argument("--jobs", type=int, default=1)
    run_parser.add_argument("--output", required=True, help="output folder (run data: keep it outside the repository)")
    for name in ("analyze", "show"):
        sub = commands.add_parser(name, help=("rebuild" if name == "analyze" else "print") + " the report of an output folder")
        sub.add_argument("output")
    args = parser.parse_args(argv)
    if args.command == "run":
        if bool(args.preset) == bool(args.config):
            parser.error("give exactly one of --preset and --config")
        config = preset_config(args.preset) if args.preset else json.loads(Path(args.config).read_text(encoding="utf-8"))
        spec = json.loads(Path(args.spec).read_text(encoding="utf-8")) if args.spec else {}
        for item in args.set:
            key, _, raw = item.partition("=")
            spec[key] = json.loads(raw)
        perturbations = list(spec.get("perturbations", []))
        for kind in args.scan:
            perturbations += scan_perturbations(config, kind)
        spec["perturbations"] = perturbations
        report = run(config, spec, jobs=args.jobs, output=args.output)
    elif args.command == "analyze":
        report = analyze(args.output)
    else:
        report = json.loads((Path(args.output) / "report.json").read_text(encoding="utf-8"))
    print(f"{report['model']['name']}: {len(report['perturbations'])} perturbations, "
          f"{report['replicates']} replicates, {report['bins']['count']} bins")
    for observable in report["observables"]:
        print(_table(report, observable))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
