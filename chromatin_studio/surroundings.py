"""Surroundings for a region of interest: inert filler in a larger sphere.

A chain alone in a sphere at the model's density is squeezed by the wall: beyond a
size-dependent separation its distances fall short of a chain inside a much larger
nucleus, and distant beads touch far too often (component study ``environment_size``).
The owner's decision of 2026-12-25 is to keep the model's core and give a region of
interest surroundings instead of a periodic box. This module is the one place that
builds them, so that every study does it the same way.

The filler has the chromatin bead's size and diffusion and no activity at all: no
binding, no reactions. It interacts through the same soft core as everything else. It
comes in two forms:

* **free beads** (``chain_beads=1``, the default and the form every run before
  2026-12-29 used): a one-bead species without bonds;
* **filler chains** (``chain_beads`` > 1): the same beads joined into inert chains of
  that many beads, built as a protein species with the chain representation and no
  stickers. Their bonds are the engine's protein-chain bonds (rest length one bead
  diameter, stiffness 20 kT per length squared; the chromatin backbone has its own
  stiffness and a bending term), so a filler chain is a plain bead-spring chain, not a
  second copy of the chromatin model.

Why the form matters (found 2026-12-29, Sox2 locus study, preliminary numbers): free
beads fill the volume but do not screen a chain's excluded volume the way surrounding
chain segments do, so a chain among free beads is swollen. A 2,500-bead chain among
10,500 free beads had mean-square distances 3 to 16% above the 70,000-bead reference
chain between 5 and 125 beads. Filler is not chromatin in either form: it carries no
loops, marks or proteins, and a result that could depend on that must be checked
against more real chain. Compare the bare chain with the reference at **every**
separation a conclusion rests on before a long run; one separation is not enough.

Earlier evidence for free beads (2026-12-25, preliminary, one case): 250 chain beads
among 1,750 free beads kept the unconfined distances to 48 kb where the chain alone lost
them at 7 kb. That shows the wall effect removed, not the absence of swelling.

Read-only with respect to a running model: these functions build configurations and
draw no random numbers.
"""
from __future__ import annotations

import copy
import math

FILLER_ID = "filler"
# Beads per unit volume, bead diameter 1: what the 1 kb preset and docs/JUSUF2026.md call
# "volume density 0.3", R = (3 N / (4 pi 0.3))^(1/3).
DEFAULT_DENSITY = 0.3
# Mean-square separation (bead units squared) per bead of the 70,000-bead reference chain
# on its plateau, and the measured onset constant: distances fall 10% short once the
# unconfined mean-square distance reaches ONSET_CONSTANT x R^2. Both are estimates for
# sizing a model (the constant's spread over four sizes was 0.34 to 0.66); the test of a
# given model is a run in a doubled environment.
PLATEAU_SLOPE = 2.0
ONSET_CONSTANT = 0.54


def sphere_radius(particles, density=DEFAULT_DENSITY):
    """Radius of the sphere that holds ``particles`` unit-diameter beads at ``density`` beads per unit volume."""
    return (3.0 * float(particles) / (4.0 * math.pi * float(density))) ** (1.0 / 3.0)


def particles_for_radius(radius, density=DEFAULT_DENSITY):
    """Number of unit-diameter beads in a sphere of ``radius`` at ``density`` beads per unit volume."""
    return int(math.ceil(4.0 * math.pi * float(density) * float(radius) ** 3 / 3.0))


def radius_for_separation(separation_beads, slope=PLATEAU_SLOPE, constant=ONSET_CONSTANT):
    """Estimated smallest sphere radius that leaves pairs ``separation_beads`` apart within
    about 10% of the unconfined chain. An estimate for sizing, not a guarantee."""
    return math.sqrt(float(slope) * float(separation_beads) / float(constant))


def particles_for_separation(separation_beads, density=DEFAULT_DENSITY, **rule):
    """Total particles (chain plus filler) the sizing rule asks for at one separation."""
    return particles_for_radius(radius_for_separation(separation_beads, **rule), density)


def filler_species(count, config, species=FILLER_ID, chain_beads=1):
    """The inert filler species for ``config``: chromatin bead size and diffusion, no activity.

    ``count`` is the number of molecules: free beads, or chains of ``chain_beads`` beads.
    The engine gives every bead of a protein chain the species' diffusion times the chain
    length, so a chain species carries the chromatin value divided by that length and each
    of its beads moves like a chromatin bead.
    """
    chromatin = config["chromatin"]
    chain_beads = int(chain_beads)
    if chain_beads < 1:
        raise ValueError("chain_beads must be at least 1.")
    chained = chain_beads > 1
    return {"id": species, "name": "Filler chain (surroundings)" if chained else "Filler bead (surroundings)",
            "color": "#9aa4b1", "count": int(count),
            "diffusion": float(chromatin["diffusion"]) / chain_beads,
            "radius": float(chromatin.get("bead_diameter", chromatin.get("bond_length", 1.0))) / 2.0,
            "valence": 1, "representation": "idr" if chained else "bead", "idr_beads": chain_beads if chained else 4,
            "sticker_fraction": 0.0 if chained else 1.0,
            "chromatin_affinity": {"unmodified": 0.0}, "on_rate": 0.0, "off_rate": 0.0,
            "writer_mark": None, "eraser_mark": None, "catalytic_rate": 0.0}


def filler_chains(config, species=FILLER_ID):
    """``(molecules, beads per molecule)`` of the filler in a configuration; ``(0, 1)`` without surroundings."""
    for protein in config.get("proteins", []):
        if protein.get("id") == species:
            size = int(protein.get("idr_beads", 1)) if protein.get("representation") == "idr" else 1
            return int(protein.get("count", 0)), size
    return 0, 1


def filler_count(config, species=FILLER_ID):
    """Number of filler beads in a configuration (0 without surroundings), free or in chains."""
    molecules, size = filler_chains(config, species)
    return molecules * size


def with_surroundings(config, particles=None, *, separation_beads=None, density=DEFAULT_DENSITY, species=FILLER_ID,
                      chain_beads=1):
    """A copy of ``config`` whose chain sits among inert filler in a larger sphere.

    ``particles`` is the total number of unit beads in the sphere, chain included. Give it
    directly, or give ``separation_beads`` (the largest separation a conclusion rests on)
    and the sizing rule chooses it. ``chain_beads`` joins the filler into chains of that
    many beads (1, the default, leaves free beads); the filler is then the largest whole
    number of chains that fits, so up to ``chain_beads - 1`` beads fewer than asked for.
    The sphere radius follows from the beads actually placed and ``density``. Other
    species are kept and not counted (the model's proteins are much smaller than a bead).
    Calling it again replaces the earlier filler. The returned configuration is not
    validated here.
    """
    if (particles is None) == (separation_beads is None):
        raise ValueError("Give either particles or separation_beads.")
    chain_beads = int(chain_beads)
    if chain_beads < 1:
        raise ValueError("chain_beads must be at least 1.")
    beads = int(config["chromatin"]["beads"])
    if particles is None:
        particles = max(beads, particles_for_separation(separation_beads, density))
    particles = int(particles)
    if particles < beads:
        raise ValueError(f"particles ({particles}) is smaller than the chain ({beads} beads).")
    molecules = (particles - beads) // chain_beads
    result = copy.deepcopy(config)
    result["proteins"] = [p for p in result.get("proteins", []) if p.get("id") != species]
    if molecules > 0:
        result["proteins"].append(filler_species(molecules, result, species, chain_beads))
    result["simulation"]["confinement_radius"] = round(sphere_radius(beads + molecules * chain_beads, density), 3)
    return result


def describe(config, species=FILLER_ID):
    """What a report should state about a model's surroundings."""
    beads = int(config["chromatin"]["beads"])
    molecules, size = filler_chains(config, species)
    filler = molecules * size
    radius = float(config["simulation"]["confinement_radius"])
    onset = ONSET_CONSTANT * radius ** 2 / PLATEAU_SLOPE
    return {"chain_beads": beads, "filler_beads": filler, "filler_chain_beads": size,
            "filler_form": "chains" if size > 1 else "free beads", "particles": beads + filler, "radius": radius,
            "density": (beads + filler) / (4.0 * math.pi * radius ** 3 / 3.0),
            "estimated_onset_beads": onset, "onset_rule": "R2_free(s) = 0.54 R^2 (estimate, spread 0.34 to 0.66)"}
