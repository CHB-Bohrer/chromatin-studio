"""Block-stepping engines: many mechanics steps, then one reaction step.

The NumPy engine evaluates every force in Python at every step and runs the
reaction rules after each one. The engines built on this module keep the same
model state and the same reaction rules (they hold a reference ``Simulation``
and call its ``advance_reactions``), but advance the mechanics in blocks
without returning to Python:

* ``compiled.CompiledSimulation``: a compiled CPU kernel (needs numba);
* ``openmm_coupled.CoupledSimulation``: OpenMM forces on a GPU or CPU device.

``reaction_interval`` k is the number of mechanics steps between reaction
steps. Every reaction step covers the whole interval k*dt: the rules read the
positions at its end and use hazards frozen over k*dt, exactly as the NumPy
engine does over one dt. With k = 1 the scheme is the NumPy engine's (move,
then react), and results are statistically equivalent to it; trajectories are
not identical, because the Gaussian noise comes from a different stream and
forces are summed in a different order. With k > 1 the result depends on k as
it depends on dt: reactions that are fast compared with k*dt, or molecules that
cross a capture range within k*dt, are resolved less finely. Compare against a
smaller k before relying on a result (``tools/fast_engine/equivalence.py``).

This module holds what the engines share: turning the reference state into
arrays, the substep rule, a starting value for k, and the block loop.
Reduced units; no physical clock is implied.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree


# --------------------------------------------------------------------------- host state -> arrays
def exclusion_keys(sim):
    """One number per particle such that exactly the bonded neighbours differ by 1.

    Chromatin bead i has key i; each protein molecule continues two above the
    previous chain, so consecutive particles of different chains differ by 2.
    """
    keys = np.zeros(len(sim.positions))
    keys[:sim.n_chromatin] = np.arange(sim.n_chromatin)
    value = float(sim.n_chromatin)
    for molecule in sim.molecules:
        value += 1.0
        for index in molecule["indices"]:
            value += 1.0
            keys[index] = value
    return keys


def state_fractions(sim):
    """Per-bead weight of every mark and of "unmodified", as the contact force uses them."""
    n = sim.n_chromatin
    if sim.sites_per_bead == 1:
        out = {key: flags.astype(float) for key, flags in sim.marks.items()}
        flags = list(sim.marks.values())
        out["unmodified"] = (~np.logical_or.reduce(flags) if flags else np.ones(n, dtype=bool)).astype(float)
        return out
    out = {key: sim.bead_mark_fraction(key) for key in sim.marks}
    any_mark = (np.logical_or.reduce(list(sim.marks.values())) if sim.marks
                else np.zeros(sim.n_sites, dtype=bool))
    out["unmodified"] = 1.0 - sim._per_bead(any_mark).mean(axis=1)
    return out


def link_table(sim, slots):
    """(n, 3*slots) array of partner index, stiffness and rest length per slot, for protein links.

    A protein-chromatin bond is held by the protein particle, a protein-protein
    bond by the partner with fewer links so far. Unused slots point at -1.
    """
    n = len(sim.positions)
    table = np.zeros((n, 3 * slots))
    table[:, 0::3] = -1.0
    used = np.zeros(n, dtype=int)
    for bond in sim.bindings:
        if bond["k"] == 0:
            continue
        a, b = int(bond["a"]), int(bond["b"])
        if bond["kind"] == "chromatin":
            holder, partner = b, a
        else:
            holder, partner = (a, b) if used[a] <= used[b] else (b, a)
        slot = used[holder]
        if slot >= slots:
            raise RuntimeError("A particle holds more links than the device force has slots for.")
        table[holder, 3 * slot:3 * slot + 3] = (partner, bond["k"], bond["rest"])
        used[holder] += 1
    return table


def cohesin_table(sim):
    """(n, 3) array: for the left bead of every cohesin, its right bead, stiffness and rest length."""
    table = np.zeros((len(sim.positions), 3))
    table[:, 0] = -1.0
    spring = float(sim.cohesin_config.get("spring_k", 0)) if sim.cohesin else 0.0
    if spring:
        for left, right in sim.cohesin:
            table[int(left)] = (int(right), spring, sim.bond_length)
    return table


def link_slots(sim):
    """Link slots a protein particle needs: the largest link capacity."""
    return max([int(p["capacity"]) for p in sim.protein_particles] + [0])


def link_reach(sim, link_energy):
    """Cutoffs of the two link forces: where the softest possible link stores ``link_energy`` kT.

    Returns (protein links, cohesin); 0 where no such link can form.
    """
    kinds = []
    protein_radii = sorted({float(p.get("radius", 0.3)) for p in sim.species.values() if int(p.get("count", 0))})
    binds = any(float(p.get("on_rate", 0)) > 0 for p in sim.species.values() if int(p.get("count", 0)))
    if binds and protein_radii:
        kinds.append((12.0, sim.bead_radius + max(protein_radii)))
    for rule in sim.config.get("interactions", []):
        if rule.get("mode", "bonds") == "attraction" or float(rule.get("on_rate", 0)) <= 0:
            continue
        stiffness = float(rule.get("strength", 1))
        if stiffness > 0 and rule["a"] in sim.species and rule["b"] in sim.species:
            kinds.append((stiffness, float(sim.species[rule["a"]].get("radius", 0.3))
                          + float(sim.species[rule["b"]].get("radius", 0.3))))
    # Nothing can be farther apart than the confinement allows (plus thermal excursions).
    limit = 2.0 * sim.radius + 10.0
    proteins = min(limit, max([rest + math.sqrt(2.0 * link_energy / k) for k, rest in kinds] + [0.0]))
    cohesin = 0.0
    if sim.cohesin_config.get("enabled") and float(sim.cohesin_config.get("spring_k", 0)) > 0:
        cohesin = min(limit, sim.bond_length + math.sqrt(2.0 * link_energy / float(sim.cohesin_config["spring_k"])))
    return proteins, cohesin


def fast_substeps(sim, well_curvature=None):
    """The reference substep rule (``Simulation.integration_substeps``), evaluated cheaply.

    Identical terms; only the mark-well curvature is gathered from the beads that
    carry the marks instead of from every pair in the chain. A test compares the
    two on live states. ``well_curvature(sim, rules)`` replaces the NumPy routine
    for that term (the compiled engine passes a compiled one).
    """
    dmax = float(np.max(sim.diffusion)) if sim.diffusion.size else 0.0
    if dmax == 0:
        return 1
    nc = sim.n_chromatin
    stiffness = np.zeros(len(sim.positions))
    stiffness[:nc] = 2 * float(sim.chrom["bond_k"])
    for a, b, k, _ in sim.idr_bonds:
        stiffness[a] += k
        stiffness[b] += k
    if sim.bindings:
        ends = np.array([(bond["a"], bond["b"]) for bond in sim.bindings], dtype=int)
        k = np.array([bond["k"] for bond in sim.bindings], dtype=float)
        stiffness += np.bincount(ends[:, 0], weights=k, minlength=len(stiffness))
        stiffness += np.bincount(ends[:, 1], weights=k, minlength=len(stiffness))
    spring = float(sim.cohesin_config.get("spring_k", 0))
    for left, right in sim.cohesin:
        stiffness[left] += spring
        stiffness[right] += spring
    stiffness[:nc] += 8 * sim.local_persistence() / sim.bond_length ** 3
    stiffness += 2 * float(sim.chrom.get("repulsion", 0)) / (2 * sim.radii) ** 2
    if sim.self_attraction is not None:
        stiffness[:nc] += sim._self_attraction_curvature()
    rules = [r for r in sim.chrom.get("state_interactions", []) if float(r["strength"]) > 0]
    if rules:
        combination = sim.chrom.get("state_interaction_combination", "deepest")
        if combination == "sum" or len(rules) == 1:
            stiffness[:nc] += (well_curvature or _well_curvature)(sim, rules)
        else:
            stiffness[:nc] += sim._chromatin_contact_state()["stiffness"]
    if sim._attraction is not None:
        stiffness += sim._attraction_terms()[2]
    for body, amplitude in zip(sim.bodies, sim._body_affinities):
        stiffness += np.abs(amplitude) / float(body["radius"]) ** 2
    stiffness += sim.confinement_stiffness
    if sim.nucleus is not None:
        stiffness += sim.nucleus.curvature_bound()
        for tether in sim.tethers:
            stiffness[tether["bead"]] += float(sim.tether_specs[tether["tether"]].get("spring_k", 2.0))
    limit = float(np.max(sim.diffusion * stiffness))
    subdivisions = max(1, int(math.ceil(sim.dt * limit / 0.35)))
    if subdivisions > 1000:
        raise ValueError("This parameter combination needs more than 1000 integration substeps per step. "
                         "Reduce dt, diffusion, bond stiffness or body affinity/strength, or increase the body radius.")
    return subdivisions


def _well_curvature(sim, rules):
    """Summed per-bead curvature bound of the mark wells (additive rules)."""
    nc = sim.n_chromatin
    states = state_fractions(sim)
    x = sim.positions[:nc]
    out = np.zeros(nc)
    for rule in rules:
        epsilon, radius = float(rule["strength"]), float(rule["radius"])
        a, b = states[rule["a"]], states[rule["b"]]
        beads = np.flatnonzero((a > 0) | (b > 0))
        if beads.size < 2:
            continue
        pairs = cKDTree(x[beads]).query_pairs(radius, output_type="ndarray")
        if not pairs.size:
            continue
        i, j = beads[pairs[:, 0]], beads[pairs[:, 1]]
        delta = x[i] - x[j]
        r2 = np.einsum("ij,ij->i", delta, delta)
        if rule["a"] == rule["b"]:
            weight = a[i] * a[j]
        else:
            p, q = a[i] * b[j], b[i] * a[j]
            weight = p + q - p * q
        eligible = (np.abs(j - i) >= rule.get("min_separation", 3)) & (r2 < radius ** 2) & (weight > 0)
        curvature = np.where(eligible, 16 * epsilon * weight / radius ** 2, 0.0)
        out += np.bincount(i, weights=curvature, minlength=nc)
        out += np.bincount(j, weights=curvature, minlength=nc)
    return out



def suggest_reaction_interval(config, max_probability=0.02, limit=250):
    """Largest interval (in steps) at which the fastest listed reaction fires with at most ``max_probability``.

    A starting point, not a guarantee: it reads the configured rate constants,
    not the multipliers a run can reach, and says nothing about how far a free
    protein moves between reaction steps. Check a result against a smaller value.
    """
    dt = float(config["simulation"]["dt"])
    rates = [0.0]
    for protein in config.get("proteins", []):
        if not int(protein.get("count", 0)):
            continue
        affinity = max([float(v) for v in protein.get("chromatin_affinity", {}).values()] + [0.0])
        rates += [float(protein.get("on_rate", 0)) * affinity, float(protein.get("off_rate", 0)),
                  float(protein.get("catalytic_rate", 0)) if protein.get("writer_mark") or protein.get("eraser_mark") else 0.0,
                  float(protein.get("nucleosome_eviction_rate", 0)), float(protein.get("nucleosome_reassembly_rate", 0)),
                  float(protein.get("nucleosome_sliding_rate", 0))]
    for rule in config.get("interactions", []):
        if rule.get("mode", "bonds") != "attraction":
            rates += [float(rule.get("on_rate", 0)), float(rule.get("off_rate", 0))]
    for mark in config.get("marks", []):
        rates += [float(mark.get("decay_rate", 0)), float(mark.get("spread_rate", 0))]
    nucleosomes = config.get("chromatin", {}).get("nucleosomes", {})
    if nucleosomes.get("enabled"):
        rates += [float(nucleosomes.get("eviction_rate", 0)), float(nucleosomes.get("reassembly_rate", 0))]
    cohesin = config.get("cohesin", {})
    if cohesin.get("enabled"):
        rates += [float(cohesin.get("step_rate", 0)), float(cohesin.get("off_rate", 0))]
    for tether in config.get("nucleus", {}).get("tethers", []) if config.get("nucleus", {}).get("enabled") else []:
        rates += [float(tether.get("attach_rate", 0)), float(tether.get("detach_rate", 0))]
    fastest = max(rates)
    if fastest <= 0:
        return int(limit)
    return int(max(1, min(limit, math.floor(-math.log1p(-max_probability) / (fastest * dt)))))




def link_pairs(sim):
    """Current reversible links as arrays: (first, second, stiffness, rest length)."""
    pairs, stiffness, rest = [], [], []
    for bond in sim.bindings:
        if bond["k"]:
            pairs.append((bond["a"], bond["b"]))
            stiffness.append(bond["k"])
            rest.append(bond["rest"])
    spring = float(sim.cohesin_config.get("spring_k", 0)) if sim.cohesin else 0.0
    if spring:
        for left, right in sim.cohesin:
            pairs.append((left, right))
            stiffness.append(spring)
            rest.append(sim.bond_length)
    return (np.asarray(pairs, dtype=np.int64).reshape(-1, 2), np.asarray(stiffness, dtype=float),
            np.asarray(rest, dtype=float))


class BlockSimulation:
    """Shared block loop. A subclass supplies the mechanics.

    Subclasses implement ``_advance(steps)`` (move the particles ``steps``
    model steps with ``self.substeps`` substeps each), ``_pull()`` (make the
    reference positions current) and ``_push()`` (take over whatever the
    reaction step changed and set ``self.substeps``). Attributes of the
    reference engine (positions, bindings, marks, snapshot, ...) are available
    on the object.
    """

    engine_name = "block"

    def _init_block(self, sim, reaction_interval, state=None):
        self._sim = sim
        if state is None:
            interval = suggest_reaction_interval(sim.config) if reaction_interval is None else reaction_interval
            self.reaction_interval = int(interval)
            self._pending = 0
            self._interval_start = float(sim.time)
        else:
            self.reaction_interval = int(state["reaction_interval"])
            self._pending = int(state["pending"])
            self._interval_start = float(state["interval_start"])
        if isinstance(self.reaction_interval, bool) or self.reaction_interval < 1:
            raise ValueError("reaction_interval must be a positive number of steps.")
        self.reaction_steps = 0 if state is None else int(state.get("reaction_steps", 0))

    def _block_state(self):
        return {"reaction_interval": self.reaction_interval, "pending": self._pending,
                "interval_start": self._interval_start, "substeps": self.substeps,
                "reaction_steps": self.reaction_steps}

    def step(self, steps: int):
        if isinstance(steps, bool) or not isinstance(steps, (int, np.integer)) or steps < 0:
            raise ValueError("steps must be a nonnegative integer")
        sim = self._sim
        remaining = int(steps)
        current = True
        while remaining:
            block = min(remaining, self.reaction_interval - self._pending)
            self._advance(block)
            self._pending += block
            remaining -= block
            sim.step_count += block
            sim.time = self._interval_start + self._pending * sim.dt
            current = False
            if self._pending == self.reaction_interval:
                self._pull()
                current = True
                end_time, end_step = sim.time, sim.step_count
                # The reaction rules read ``time`` as the start of their interval.
                sim.time, sim.step_count = self._interval_start, end_step - 1
                try:
                    sim.advance_reactions(self.reaction_interval * sim.dt)
                finally:
                    sim.time, sim.step_count = end_time, end_step
                self._interval_start = end_time
                self._pending = 0
                self.reaction_steps += 1
                self._push()
        if not current:
            self._pull()

    def snapshot(self):
        return self._sim.snapshot()

    @property
    def reference(self):
        """The reference engine object that holds the model state."""
        return self._sim

    def __getattr__(self, name):
        if name == "_sim":
            raise AttributeError(name)
        return getattr(self._sim, name)
