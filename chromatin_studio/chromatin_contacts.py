"""Effective mark-dependent chromatin attraction in reduced energy units.

Each rule "beads with mark A attract beads with mark B" is a smooth well
U = -eps * w * (1 - r^2/R^2)^2 for r < R, where w weights the well by how much
of each bead carries the marks:

* With one nucleosome site per bead, a mark is present or absent, so w is 0 or
  1 (a pair is eligible when one bead has A and the other B).
* With several sites per bead (``nucleosomes_per_bead`` > 1), the engine passes
  the fraction f of each bead's sites carrying the mark, and
  w = f_A(i) f_B(j) for A = B, or the probability that either orientation
  matches, p + q - p q with p = f_A(i) f_B(j) and q = f_B(i) f_A(j), for A != B.
  A bead whose nucleosomes are half marked therefore attracts less than a fully
  marked one. [Assumption: the product form is the simplest mean-field
  coarse-graining; its scale is to be calibrated against the
  nucleosome-resolution model.]

How several rules on one pair combine is set by ``combination``:

* ``"sum"``: every applicable well adds, as independent attractions do. This
  is the rule for new models.
* ``"deepest"`` (legacy, used when the setting is absent so saved models
  replay exactly): only the deepest well counts. It was chosen so that two
  rules describing the same contact (for example A-A and A-B on beads carrying
  both marks) are not double counted.

Changing marks changes the energy landscape, an active phenomenological
coupling rather than an equilibrium mark mechanism.
"""
import numpy as np

from .neighbors import neighbor_pairs

COMBINATIONS = ("deepest", "sum")


def compute_chromatin_contacts(positions, marks, rules, combination="deepest", unmodified=None):
    """Forces, energy, curvature bound and a report for state-selective attraction.

    ``marks`` maps mark ids to per-bead boolean flags or fractions in [0, 1].
    ``unmodified`` optionally gives the per-bead fraction with no mark; by
    default it is the complement of the union of boolean flags.
    """
    if combination not in COMBINATIONS:
        raise ValueError(f"combination must be one of {COMBINATIONS}")
    positions = np.asarray(positions, dtype=float)
    n = len(positions)
    force = np.zeros_like(positions)
    stiffness = np.zeros(n)
    reports = [dict(a=r["a"], b=r["b"], strength=r["strength"],
                    radius=r["radius"], min_separation=r.get("min_separation", 3),
                    contacts=0, energy=0.0) for r in rules]
    result = dict(forces=force, stiffness=stiffness, energy=0.0,
                  report=dict(rules=reports, total_contacts=0, energy=0.0, combination=combination))
    positive = [r for r in rules if r["strength"] > 0]
    if not positive:
        return result
    pairs = neighbor_pairs(positions, max(r["radius"] for r in positive))
    if not len(pairs):
        return result
    i, j = pairs.T
    delta = positions[i] - positions[j]
    r2 = np.einsum("ij,ij->i", delta, delta)
    states = {key: np.asarray(value, dtype=float) for key, value in marks.items()}
    if unmodified is not None:
        states["unmodified"] = np.asarray(unmodified, dtype=float)
    else:
        flags = [np.asarray(value, dtype=bool) for value in marks.values()]
        states["unmodified"] = (~np.logical_or.reduce(flags) if flags else np.ones(n, dtype=bool)).astype(float)
    energy = np.zeros(len(pairs))
    winner = np.full(len(pairs), -1, dtype=int)
    coefficient = np.zeros(len(pairs))
    curvature = np.zeros(len(pairs))
    rule_energy = np.zeros((len(rules), len(pairs)))
    for k, rule in enumerate(rules):
        epsilon, radius = float(rule["strength"]), float(rule["radius"])
        if epsilon <= 0:
            continue
        a, b = states[rule["a"]], states[rule["b"]]
        if rule["a"] == rule["b"]:
            weight = a[i] * a[j]
        else:
            p, q = a[i] * b[j], b[i] * a[j]
            weight = p + q - p * q
        eligible = (j - i >= rule.get("min_separation", 3)) & (r2 < radius**2) & (weight > 0)
        shape = 1 - r2 / radius**2
        well = np.where(eligible, -epsilon * weight * shape**2, 0.0)
        pair_coefficient = -4 * epsilon * weight / radius**2 * shape
        pair_curvature = 16 * epsilon * weight / radius**2
        if combination == "sum":
            energy += well
            coefficient += np.where(eligible, pair_coefficient, 0.0)
            curvature += np.where(eligible, pair_curvature, 0.0)
            rule_energy[k] = well
            winner[eligible] = k
        else:
            choose = eligible & (well < energy)
            winner[choose] = k
            energy[choose] = well[choose]
            coefficient[choose] = pair_coefficient[choose]
            curvature[eligible] = np.maximum(curvature[eligible], pair_curvature[eligible])
    pair_force = coefficient[:, None] * delta
    np.add.at(force, i, pair_force)
    np.add.at(force, j, -pair_force)
    np.add.at(stiffness, i, curvature)
    np.add.at(stiffness, j, curvature)
    for k, report in enumerate(reports):
        if combination == "sum":
            report.update(contacts=int(np.count_nonzero(rule_energy[k])), energy=float(rule_energy[k].sum()))
        else:
            selected = winner == k
            report.update(contacts=int(selected.sum()), energy=float(energy[selected].sum()))
    total = float(energy.sum())
    result["energy"] = total
    result["report"].update(total_contacts=int((winner >= 0).sum()), energy=total)
    return result
