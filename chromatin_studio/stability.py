"""Does the configured chromatin attraction exceed what the bounded soft core can hold apart?

Chromatin beads repel through a bounded soft core, U = eps/2 * (1 - r^2/sigma^2)^2 inside
the bead diameter sigma: two beads on top of each other cost only eps/2. Attraction wells
between beads are wider than the core. For a pair potential u(r) that is bounded at r = 0,
the energy of a dense group of N mutually attracting beads is about N * rho / 2 times the
volume integral I of u. When I is negative, a denser group always has a lower energy, the
entropy lost grows only with the logarithm of the density, and a large group compacts with
no limiting density (the potential is not stable in Ruelle's sense). What the simulation
then shows is a property of the soft core, not of chromatin.

For one well of the state-selective form, -E * (1 - r^2/R^2)^2, the integral changes sign
at the **collapse depth**

    E* = eps/2 * (sigma / R)^3

(0.89 kT for the 1 kb model with eps 6, sigma 1 and R 1.5; 0.38 kT at R 2). This was seen
directly in the calibration chains of tools/calibration/contacts/ (2026-12-25): attracting
nucleosomes were stable just below the depth and collapsed above it.

The check is static and read-only. It looks at the wells between chromatin beads
(``chromatin.state_interactions`` with their combination rule, and the uniform
``chromatin.self_attraction``) for a group of beads that all carry the same state at full
weight, and for two-state mixtures. It does not include attraction mediated by bound
proteins, and it says nothing about small groups: a handful of beads above the depth form a
tight cluster, not a collapsing phase, so the report gives the number of beads that carry
each state at the start. Protein sticker attraction (``interactions`` with mode
``attraction``) has a steep core of its own and is not affected.
"""
import math
import warnings

import numpy as np


class AttractionStabilityWarning(UserWarning):
    """Chromatin attraction above the depth the bounded soft core can balance."""

_SHAPE = 8.0 / 105.0          # integral of (1 - x^2)^2 x^2 over 0..1


def core_integral(repulsion, diameter):
    """Volume integral of the soft core eps/2 (1 - r^2/sigma^2)^2 (kT * length^3)."""
    return 0.5 * float(repulsion) * 4 * math.pi * float(diameter) ** 3 * _SHAPE


def well_integral(strength, radius):
    """Volume integral of the magnitude of a state-selective well E (1 - r^2/R^2)^2."""
    return float(strength) * 4 * math.pi * float(radius) ** 3 * _SHAPE


def self_attraction_integral(strength, diameter, cutoff):
    """Volume integral of the magnitude of the uniform well: flat at the depth inside contact,
    (1 - s^2)^2 with s = (r - sigma)/(rc - sigma) between contact and the cutoff."""
    sigma, rc = float(diameter), float(cutoff)
    r = np.linspace(sigma, rc, 2001)
    s = (r - sigma) / (rc - sigma)
    y = (1 - s * s) ** 2 * 4 * math.pi * r * r
    shell = float(np.sum((y[1:] + y[:-1]) * np.diff(r)) / 2)
    return float(strength) * (4 * math.pi * sigma ** 3 / 3 + shell)


def collapse_depth(repulsion, diameter, radius):
    """Depth of one state-selective well of this radius at which the pair integral changes sign (kT)."""
    return 0.5 * float(repulsion) * (float(diameter) / float(radius)) ** 3


def _state_counts(config):
    """Beads that carry each mark in ``chromatin.initial_marks``, and beads with none."""
    chrom = config.get("chromatin", {})
    n = int(chrom.get("beads", 0))
    flags = {}
    for region in chrom.get("initial_marks", []) or []:
        try:
            a, b = int(region["start"]), int(region["end"])
        except (KeyError, TypeError, ValueError):
            continue
        flags.setdefault(str(region.get("mark")), np.zeros(n, dtype=bool))[max(0, a):min(n, b + 1)] = True
    counts = {k: int(v.sum()) for k, v in flags.items()}
    marked = np.logical_or.reduce(list(flags.values())) if flags else np.zeros(n, dtype=bool)
    counts["unmodified"] = int(n - marked.sum())
    return counts


def attraction_stability(config):
    """Report on the chromatin attraction of a configuration against the soft core's limit.

    Returns ``dict(core_integral, rows, unstable)``. Each row describes one group: a single
    state (``states`` has one entry) or the worst mixture of two states. ``ratio`` is the
    attraction's volume integral divided by the core's; a group with ``ratio`` >= 1 has a
    negative pair integral. ``rules`` lists the wells that act inside the group, each with its
    own collapse depth. Nothing is drawn from a random stream and the configuration is not changed.
    """
    chrom = config.get("chromatin", {}) or {}
    repulsion = float(chrom.get("repulsion", 0) or 0)
    bond = float(chrom.get("bond_length", 1.0) or 1.0)
    diameter = float(chrom.get("bead_diameter") or bond)
    core = core_integral(repulsion, diameter)
    rules = [r for r in (chrom.get("state_interactions") or [])
             if isinstance(r, dict) and float(r.get("strength", 0) or 0) > 0 and float(r.get("radius", 0) or 0) > 0]
    combination = chrom.get("state_interaction_combination", "deepest")
    well = chrom.get("self_attraction") or {}
    uniform = 0.0
    if float(well.get("strength", 0) or 0) > 0:
        uniform = self_attraction_integral(well["strength"], diameter, float(well.get("range", 1.5)) * diameter)
    counts = _state_counts(config)
    states = sorted({str(r[k]) for r in rules for k in ("a", "b")})
    if uniform and not states:
        states = ["unmodified"]

    def between(a, b):
        """Wells acting between a bead in state a and one in state b, and their summed integral."""
        hit = [r for r in rules if {str(r["a"]), str(r["b"])} == {a, b}]
        if combination != "sum" and len(hit) > 1:            # legacy rule: only the deepest well counts
            hit = [max(hit, key=lambda r: float(r["strength"]))]
        return hit, sum(well_integral(r["strength"], r["radius"]) for r in hit) + uniform

    def describe(hit):
        return [dict(a=str(r["a"]), b=str(r["b"]), strength=float(r["strength"]), radius=float(r["radius"]),
                     collapse_depth=collapse_depth(repulsion, diameter, r["radius"])) for r in hit]

    rows = []
    for a in states:
        hit, attraction = between(a, a)
        if attraction <= 0:
            continue
        rows.append(dict(states=[a], fractions=[1.0], ratio=attraction / core if core > 0 else math.inf,
                         rules=describe(hit), uniform=bool(uniform), beads_at_start=counts.get(a, 0)))
    pure = {row["states"][0]: row["ratio"] for row in rows}
    for i, a in enumerate(states):
        for b in states[i + 1:]:
            cross, attraction = between(a, b)
            if not cross:
                continue
            t = np.linspace(0.0, 1.0, 101)
            # Mean pair integral of a mixture with a fraction t of state a (attraction over core).
            aa, bb = pure.get(a, 0.0), pure.get(b, 0.0)
            ab = attraction / core if core > 0 else math.inf
            ratio = t * t * aa + 2 * t * (1 - t) * ab + (1 - t) ** 2 * bb
            k = int(np.argmax(ratio))
            if ratio[k] > max(aa, bb) + 1e-12:
                rows.append(dict(states=[a, b], fractions=[float(t[k]), float(1 - t[k])], ratio=float(ratio[k]),
                                 rules=describe(between(a, a)[0] + cross + between(b, b)[0]), uniform=bool(uniform),
                                 beads_at_start=counts.get(a, 0) + counts.get(b, 0)))
    return dict(core_integral=core, repulsion=repulsion, bead_diameter=diameter, rows=rows,
                unstable=[row for row in rows if row["ratio"] >= 1.0])


def stability_warnings(config):
    """One plain sentence per group whose attraction is above the soft core's limit."""
    try:
        report = attraction_stability(config)
    except (TypeError, ValueError, KeyError, AttributeError):
        return []                                            # an invalid configuration is reported by the validator
    out = []
    for row in report["unstable"]:
        who = " with ".join(row["states"])
        wells = "; ".join(f"{r['a']}-{r['b']} {r['strength']:g} kT at radius {r['radius']:g} (limit for one such well "
                          f"{r['collapse_depth']:.2f} kT)" for r in row["rules"])
        if row["uniform"]:
            wells = (wells + "; " if wells else "") + "the uniform self-attraction"
        n = row["beads_at_start"]
        out.append(
            f"Chromatin attraction above the soft core's collapse limit for {who} beads: {wells}. The attraction is "
            f"{row['ratio']:.1f} times what the bounded soft core (repulsion {report['repulsion']:g}, bead diameter "
            f"{report['bead_diameter']:g}) can balance. A few such beads form a tight cluster; a large group compacts "
            f"without a limiting density, and its contacts then reflect the soft core, not chromatin. "
            f"{n} bead{'s' if n != 1 else ''} carr{'y' if n != 1 else 'ies'} "
            f"{'these states' if len(row['states']) > 1 else 'this state'} at the start.")
    return out


def warn_if_unstable(config):
    """The sentences of ``stability_warnings``, also raised as Python warnings (shown once each)
    so that a headless run reports them."""
    messages = stability_warnings(config)
    for message in messages:
        warnings.warn(message, AttractionStabilityWarning, stacklevel=3)
    return messages


def main(argv=None):
    import argparse
    import json
    from pathlib import Path

    from .schema import PRESETS, preset_config

    parser = argparse.ArgumentParser(description="Check chromatin attraction against the soft core's collapse limit.")
    parser.add_argument("--preset", action="append", help="preset id (repeatable); default: every preset")
    parser.add_argument("--config", action="append", help="model JSON file (repeatable)")
    args = parser.parse_args(argv)
    targets = [(name, preset_config(name)) for name in (args.preset or [])]
    for path in args.config or []:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        targets.append((path, data.get("config", data) if isinstance(data, dict) else data))
    if not targets:
        targets = [(p["id"], preset_config(p["id"])) for p in PRESETS]
    above = 0
    for name, config in targets:
        report = attraction_stability(config)
        if not report["rows"]:
            print(f"{name}: no attraction between chromatin beads")
        for row in report["rows"]:
            wells = ", ".join(f"{r['a']}-{r['b']} {r['strength']:g} kT at radius {r['radius']:g} (limit {r['collapse_depth']:.2f})"
                              for r in row["rules"]) + (" + uniform self-attraction" if row["uniform"] else "")
            verdict = "ABOVE the limit" if row["ratio"] >= 1 else "below the limit"
            above += row["ratio"] >= 1
            print(f"{name}: {' with '.join(row['states'])}: {wells}; attraction / core = {row['ratio']:.2f}, {verdict}; "
                  f"{row['beads_at_start']} beads at the start")
    return 1 if above else 0


if __name__ == "__main__":
    raise SystemExit(main())
