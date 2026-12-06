"""Reader/factor parameter sets for the bead-interior reference, one per protein of coarse_1kb.

Each species lists its site kinds in the order used by the engine's bead_rate_table, with a
relative affinity and a release factor per kind (relative to the species' release at its
strongest kind). Mechanics are gpu_reference.HP1_STUDY. Sources and what is assumed:

hp1 (HP1alpha reading H3K9me3): Kilic et al. 2015 Nat Commun 6:7313 (12-nucleosome arrays):
    unmodified arrays bind rarely (affinity 0.05 of H3K9me3, the hp1_mark_density value) and
    release faster (0.13 s / 0.08 s = x1.6). No nucleosome: no binding.
activator (Sox2-like TF, mouse ES cells): Chen et al. 2014 Cell 156:1274 (specific 12-15 s,
    nonspecific 0.75-0.9 s; set in time units by the clock, not here). Nucleosome-free DNA is
    the accessible kind (1). Nucleosomal sites: association x0.1 with release unchanged, an
    assumption between occlusion and dissociation-rate compensation (Donovan et al. 2019/2023:
    association 50-270x slower, release 1-130x slower for non-pioneers; Sox2 is a pioneer that
    binds nucleosomal motifs, Li et al. 2019 Cell Rep 28:2689). H3K9me3 nucleosomes a further
    x0.1 (heterochromatin resists OSK binding, Soufi et al. 2012 Cell 151:994; magnitude assumed).
    H3K27ac is not read by the TF (acts as unmodified).
p300 (coactivator, H3K27ac writer): Ferrie et al. 2023 Mol Cell 83:4290 (live-cell tracking:
    chromatin binding mainly through TF-interaction domains, bound fraction 0.51, FRAP residence
    about 26 s). Bromodomain preference for acetylated histones taken as a modest x2 (assumed);
    vacant sites carry no marks and count as unmodified.
"""

SPECIES = {
    "hp1": {"kinds": ["vacant", "unmodified", "H3K9me3"], "affinity": [0.0, 0.05, 1.0], "release": [1.0, 1.6, 1.0]},
    "activator": {"kinds": ["vacant", "unmodified", "H3K9me3"], "affinity": [1.0, 0.1, 0.01], "release": [1.0, 1.0, 1.0]},
    "p300": {"kinds": ["unmodified", "H3K27ac"], "affinity": [1.0, 2.0], "release": [1.0, 1.0]},
}
