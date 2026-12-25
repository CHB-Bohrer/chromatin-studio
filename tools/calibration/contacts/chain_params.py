"""Parameters of the two chains of the contact calibration (shared by chain_gpu.py and chain_cpu.py)."""
import math
import os
import subprocess

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

# 200 bp reference used until 2026-12-25 (repository nucleosome_unit defaults; 12.94 nm per unit,
# NUCLEOSOME_CLOCK). Its bending stiffness makes 1 kb 37 nm long, against 22 nm in the 1 kb chain,
# so raw contacts of the two models could not agree (paper Section 11, polymer_match.py).
FINE_LEGACY = dict(bond_length=0.85, bond_k=45.0, persistence=2.0, repulsion=8.0, sigma=0.85,
                   confinement_k=30.0, diffusion=0.08, well_radius=1.25, min_sep=3, group=5,
                   nm_per_unit=12.94, nucleosomes_per_monomer=1)
# 200 bp reference from 2026-12-25: a relaxed zigzag of touching nucleosomes. No bending stiffness.
# ``zigzag`` (kT) folds each nucleosome back towards its second neighbour, as in the zigzag
# arrangement seen in situ (Hou et al. 2023) and in reconstituted fibres (Song et al. 2014);
# ``baseline_well`` (kT) is a weak attraction between all nucleosomes at least ``min_sep`` apart
# (about half the depth at which it would cancel the soft core's second virial coefficient).
# The two values were chosen so that the chain, read at 1 kb, has the size of the 1 kb chain,
# which comes from the Fbn2 fit: R(s) within 4% for 2-20 kb (polymer_match.py, paper Section 11).
FINE = dict(FINE_LEGACY, persistence=0.0, zigzag=3.0, baseline_well=0.4)
# 1 kb model (coarse_1kb / Jusuf 2026 mechanics; 21.3 nm per unit, KB1_CLOCK).
COARSE = dict(bond_length=1.0, bond_k=200.0, persistence=0.05, repulsion=6.0, sigma=1.0,
              confinement_k=1.0, diffusion=0.08, well_radius=1.5, min_sep=3, group=1,
              nm_per_unit=21.3, nucleosomes_per_monomer=5)
# The 1 kb model's own wall (Jusuf 2026: slope 1 kT per diameter) is soft: in a 400 kb sphere 17% of
# the beads sit outside the nominal radius and the chain fills about 1.2 times the nominal volume,
# while the reference's wall holds it within 2%. For a comparison in the same volume the 1 kb chain
# gets the reference's wall, the same stiffness in kT per nm^2 (81 kT per unit^2).
COARSE_WALLED = dict(COARSE, confinement_k=FINE["confinement_k"] * (COARSE["nm_per_unit"] / FINE["nm_per_unit"]) ** 2)
MM_TO_PER_NM3 = 6.02214076e23 * 1e-3 / 1e24      # mM -> molecules per nm^3


def confinement_radius(p, n_monomers, nucleosome_mM):
    """Sphere radius (model units) holding the chain at the given nucleosome concentration."""
    nucleosomes = n_monomers * p["nucleosomes_per_monomer"]
    volume_nm3 = nucleosomes / (nucleosome_mM * MM_TO_PER_NM3)
    return (3 * volume_nm3 / (4 * math.pi)) ** (1 / 3) / p["nm_per_unit"]


def matched_coarse_density(nucleosome_mM):
    """1 kb beads per unit^3 that put the 1 kb chain at the given nucleosome concentration,
    i.e. in the same volume in nm^3 as a 200 bp reference at that concentration."""
    return nucleosome_mM * MM_TO_PER_NM3 * COARSE["nm_per_unit"] ** 3 / COARSE["nucleosomes_per_monomer"]


def collapse_depth(p):
    """Total well depth (kT) above which the chain is unstable.

    The soft core is bounded (repulsion/2 at full overlap) and the well reaches further than the
    core, so once the volume integral of the pair energy turns negative, piling monomers on top
    of each other lowers the energy without limit and attracting monomers collapse into a point.
    Both terms have the form (1 - r^2/a^2)^2, so the integral changes sign at
    repulsion/2 * (sigma / well_radius)^3: 1.26 kT for the 200 bp chains, 0.89 kT for the 1 kb
    chain. A marked pair on the zigzag chain feels ``baseline_well`` plus the mark's depth."""
    return 0.5 * p["repulsion"] * (p["sigma"] / p["well_radius"]) ** 3


COARSE_DENSITY = 0.3                                      # beads per unit^3, the 1 kb model's own packing (Jusuf 2026)
COARSE_MM = COARSE_DENSITY * COARSE["nucleosomes_per_monomer"] / COARSE["nm_per_unit"] ** 3 / MM_TO_PER_NM3


def source_state():
    """Commit of the repository and whether tracked files differ from it (provenance of a run)."""
    try:
        commit = subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--untracked-files=no"],
                                    capture_output=True, text=True, check=True).stdout.strip())
        return dict(commit=commit, dirty=dirty)
    except Exception:                                                    # no git: provenance not recorded
        return dict(commit=None, dirty=None)
