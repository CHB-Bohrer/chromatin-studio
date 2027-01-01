"""Versioned model configuration and strict validation for local simulations.

Chromatin regions use zero-based, inclusive bead indices. At resolution b bp,
bead i covers genomic coordinates [i*b, (i+1)*b); a region [start, end] covers
[start*b, (end+1)*b). Genomic coordinates label the model, not its time units.
"""

import copy
import math
import re


# Sizes above these run, with a warning: they are where the live CPU engine and
# the 3D view were comfortable, not limits of the model. Large models should
# use the GPU engine and a thinned display.
MAX_CHROMATIN_BEADS = 4000
MAX_PARTICLES = 6000
MAX_PROTEIN_CHAIN_BEADS = 4000     # one protein chain; IDR models use 2 to 16, inert filler chains more
HARD_BEAD_LIMIT = 10**8            # guards against typos only
PHASE_SEPARATION_DEPTH = 1.5       # scaffold-scaffold contact depth (kT); see docs/PROJECT_STATUS.md
MAX_GENES = 256
MAX_COHESIN = 256
MAX_REGULATORY_REGIONS = 128
MAX_TRANSCRIPTS = 5000


LIMITATIONS = [
    "Dynamics are stored in reduced units. Physical interpretation requires a documented length scale and an MSD-derived clock; attaching a mapping does not validate the biological model.",
    "Speckles and nucleoli are imposed stationary affinity fields. Protein assemblies can form independently; nucleolar subphases and rRNA processing are not modeled.",
    "IDRs are explicit domain-bead sticker chains, not residue-level or sequence-parametrized CALVADOS proteins.",
    "Independent particle drag omits hydrodynamic coupling; soft excluded volume can allow chain crossings.",
    "Histone marks are independent binary flags per bead; a nucleosome-unit bead can carry these flags but does not resolve histone tails, individual residues, or wrapped DNA.",
    "Regulatory gains and state-selective chromatin attraction are configurable hypotheses; protein preferences are encounter multipliers, not measured dissociation constants.",
    "Transcription-dependent persistence and processing enhancement are configurable hypotheses, not universal biological laws.",
    "Assembly and gene parameters are illustrative. Seeing a cluster is not evidence of calibrated liquid-liquid phase separation.",
]


def _protein(identifier, name, color, count, **overrides):
    value = dict(id=identifier, name=name, color=color, count=count, diffusion=0.5,
                 radius=0.28, valence=3, representation="bead", idr_beads=4,
                 sticker_fraction=0.75, chromatin_affinity={"unmodified": 0.15},
                 on_rate=1.2, off_rate=0.4, writer_mark=None, eraser_mark=None,
                 catalytic_rate=0.8)
    value.update(overrides)
    return value


def default_config():
    return {
        "version": "0.1", "name": "Chromatin × nuclear bodies", "seed": 42,
        # 96 kb at one coarse nucleosome unit (200 bp) per bead. Region and
        # barrier positions keep the genomic layout of the earlier 1 kb model
        # (bead i at 1 kb is beads 5i..5i+4 here). Mechanics and rates are per
        # bead and were not rescaled; they remain illustrative.
        "simulation": {"dt": 0.002, "steps_per_frame": 10, "confinement_radius": 14.0},
        "chromatin": {"beads": 480, "bp_per_bead": 200, "representation": "nucleosome_unit",
                      "bond_length": 0.85,
                      "bond_k": 45.0, "diffusion": 0.08, "persistence_length": 2.0,
                      "repulsion": 8.0,
                      "initial_marks": [{"start": 40, "end": 129, "mark": "H3K9me3"},
                                        {"start": 200, "end": 294, "mark": "H3K27ac"}],
                      "barriers": [{"bead": 150, "direction": "right"},
                                   {"bead": 345, "direction": "left"}]},
        "marks": [
            {"id": "H3K9me3", "name": "H3K9me3", "color": "#8064b0", "decay_rate": 0.015, "spread_rate": 0.04, "contact_radius": 1.25},
            {"id": "H3K27ac", "name": "H3K27ac", "color": "#dfaa49", "decay_rate": 0.02, "spread_rate": 0.01, "contact_radius": 1.25},
        ],
        "proteins": [
            _protein("hp1", "HP1-like reader", "#8d71bc", 12,
                     chromatin_affinity={"unmodified": 0.04, "H3K9me3": 4.0, "H3K27ac": 0.04}),
            _protein("writer", "H3K9 writer", "#b196cf", 6, writer_mark="H3K9me3",
                     chromatin_affinity={"unmodified": 0.1, "H3K9me3": 3.0}),
            _protein("srrm2", "SRRM2-like scaffold", "#399c97", 8, representation="idr", idr_beads=4,
                     valence=5, diffusion=0.35, chromatin_affinity={"unmodified": 0.08, "H3K27ac": 0.5}),
            _protein("npm1", "NPM1-like scaffold", "#c67c68", 7, representation="idr", idr_beads=4,
                     valence=5, diffusion=0.35, chromatin_affinity={"unmodified": 0.05}),
            _protein("activator", "Activator", "#d6a34a", 10, valence=2, diffusion=0.8,
                     chromatin_affinity={"unmodified": 0.3, "H3K27ac": 3.0, "H3K9me3": 0.02}),
            _protein("p300", "Acetylation writer", "#bfa357", 4, writer_mark="H3K27ac",
                     chromatin_affinity={"unmodified": 0.25, "H3K27ac": 2.0}),
        ],
        "interactions": [
            {"a": "hp1", "b": "hp1", "strength": 4.0, "on_rate": 1.2, "off_rate": 0.35, "radius": 1.1},
            {"a": "srrm2", "b": "srrm2", "strength": 4.0, "on_rate": 1.8, "off_rate": 0.3, "radius": 1.1},
            {"a": "npm1", "b": "npm1", "strength": 4.0, "on_rate": 1.8, "off_rate": 0.3, "radius": 1.1},
            {"a": "srrm2", "b": "activator", "strength": 2.0, "on_rate": 1.0, "off_rate": 0.5, "radius": 1.1},
        ],
        "bodies": [
            {"id": "speckle", "name": "Nuclear speckle", "kind": "speckle", "color": "#4caaa3",
             "center": [-3.0, 2.0, 0.0], "radius": 2.6, "strength": 1.0,
             "chromatin_affinity": 0.3, "protein_affinity": {"srrm2": 4.0, "activator": 2.0, "p300": 1.0}, "enabled": True},
            {"id": "nucleolus", "name": "Nucleolus", "kind": "nucleolus", "color": "#c17b67",
             "center": [3.4, -2.1, 0.0], "radius": 2.7, "strength": 1.0,
             "chromatin_affinity": -0.4, "protein_affinity": {"npm1": 4.0, "hp1": 0.5}, "enabled": True},
        ],
        "cohesin": {"enabled": True, "count": 3, "step_rate": 1.5, "off_rate": 0.08, "spring_k": 2.5},
        "genes": [{"id": "gene_a", "name": "Gene A", "start": 200, "end": 294,
                   "on_rate": 0.3, "off_rate": 0.2, "initiation_rate": 1.0,
                   "elongation_rate": 3.0, "processing_rate": 0.5, "rna_decay_rate": 0.03,
                   "activator_species": "activator", "required_mark": "H3K27ac",
                   "repressive_mark": "H3K9me3", "speckle_gain": 2.0,
                   "persistence_multiplier": 0.65}],
    }


# "main": the 1 kb model the project focuses on. "reference": finer (200 bp)
# and coarser (10 kb) models kept for calibrating the 1 kb bead interior and for
# replaying earlier results; they are not the scale of new work (owner, 2026-12-05).
PRESETS = [
    {"id": "coarse_1kb", "group": "main", "name": "1 kb working model · 2 Mb", "description": "The main model: Jusuf et al. 2026 polymer and loop extrusion at 1 kb per bead, with five nucleosome sites inside every bead (occupancy, marks and bound factors per site), a TF, a coactivator that writes H3K27ac, an HP1 reader on an H3K9me3 domain and one transcribed gene. Rates are illustrative; no fitted clock."},
    {"id": "jusuf2026_1kb", "group": "main", "name": "Jusuf 2026 polymer · 2 Mb at 1 kb", "description": "One 2 Mb unit of the Jusuf et al. 2026 loop-extrusion model: 1 kb beads, their bond, angle and soft-core forces, 14 CTCF sites with capture probabilities, 11 enhancer/promoter elements with a weak mutual attraction (0.3 kT, capped below the soft core's collapse depth; the published 3 kT is the preset below) and 300 kb / 240 kb extruders. Reduced time; no fitted clock."},
    {"id": "jusuf2026_1kb_published", "group": "reference", "name": "Jusuf 2026 polymer · published E-P stickiness", "description": "The Jusuf 2026 polymer with its 11 sticky enhancer/promoter elements at the published strength (pair minimum 3 kT). On this engine's soft core that well is far above the collapse depth: once the elements are together in one cluster they do not separate again, and the cluster sits inside one bead's volume. Kept for comparison with the published model."},
    {"id": "sox2_locus_1kb", "group": "main", "name": "Sox2 locus · mouse ES cells · 2 Mb at 1 kb", "description": "mm10 chr3:33.65-35.65 Mb with the Sox2 start at bead 1000: the Jusuf 2026 polymer and extruders, 22 CTCF sites placed and oriented from ChIP-seq peaks and motif strand, and the working model's TF, coactivator, nucleosome sites and gene placed on the Sox2 promoter and its control region 105-112 kb away. Positions are from public data; protein, mark and gene rates are illustrative; no fitted clock."},
    {"id": "nuclear", "group": "reference", "name": "Nuclear neighborhood", "description": "96 kb at 200 bp per bead (480 nucleosome units): six species, two nuclear landmarks, writers, IDRs and cohesin."},
    {"id": "assembly", "group": "reference", "name": "Multivalent assembly", "description": "Explicit flexible sticker chains with higher-order binding on 64 kb at 200 bp per bead; no imposed bodies."},
    {"id": "epigenetic", "group": "reference", "name": "Reader–writer memory", "description": "Mark-dependent binding and spreading on 96 kb at 200 bp per bead."},
    {"id": "extrusion", "group": "reference", "name": "Loop extrusion", "description": "Cohesin movement with directional barriers and a transcribing gene on 96 kb at 200 bp per bead."},
    {"id": "twenty_mb", "group": "reference", "name": "20 Mb chromatin", "description": "2,000 beads at 10 kb each, six protein species, six gene regions and 24 cohesins; illustrative reduced-unit dynamics."},
    {"id": "regulatory_20mb", "group": "reference", "name": "20 Mb regulatory landscape", "description": "Enhancers, promoters, TF–coactivator recruitment and mark-selective attraction at 10 kb per bead; sub-bead elements are unresolved."},
    {"id": "nucleosome_locus", "group": "reference", "name": "80 kb nucleosome-unit locus", "description": "400 beads at a chosen 200 bp repeat, with enhancers, promoters and coactivators; coarse nucleosome units, without wrapped-DNA geometry."},
    {"id": "nucleosome_transcription", "group": "reference", "name": "Nucleosome access & RNA · 80 kb", "description": "Dynamic occupancy, TF accessibility, local stiffness, individual polymerases and diffusing RNA at 200 bp per bead."},
    {"id": "nucleosome_access", "group": "reference", "name": "Live nucleosome access · 25.6 kb", "description": "128 nucleosome units, open regions, distinct TF access and residence preferences, and a recruited sliding/evicting remodeler. Illustrative kinetics."},
    {"id": "transcription_20mb", "group": "reference", "name": "20 Mb transcription landscape", "description": "Individual polymerases and RNA with effective occupancy/accessibility states in 10 kb bins; individual nucleosomes remain unresolved."},
    {"id": "manuscript_locus", "group": "reference", "name": "Manuscript hypotheses · 80 kb", "description": "Coarse nucleosome units, TF/coactivators, acetylation and Polycomb hypotheses, and optional nuclear-environment responses. Illustrative parameters, not a fit to the manuscript."},
    {"id": "phase_separation", "group": "reference", "name": "Phase separation · 80 kb", "description": "One-bead scaffold and client proteins with attraction-mode pair wells around an 80 kb chain at 200 bp per bead. Runs on the GPU engine; well depths are illustrative."},
    {"id": "manuscript_20mb", "group": "reference", "name": "Manuscript hypotheses · 20 Mb", "description": "The same candidate mechanisms across a 20 Mb coarse chain; occupancy represents 10 kb bins, not individual nucleosomes. Use matched ablations."},
]


def preset_config(identifier):
    c = default_config()
    if identifier == "nuclear":
        return c
    if identifier == "assembly":
        c["name"] = "Multivalent IDR assembly"
        c["chromatin"]["beads"] = 320          # 64 kb at 200 bp per bead
        c["chromatin"]["barriers"] = []
        c["chromatin"]["initial_marks"] = []
        c["genes"] = []
        c["cohesin"]["enabled"] = False
        c["bodies"] = []
        c["proteins"] = [p for p in c["proteins"] if p["id"] in ("srrm2", "npm1")]
        for p in c["proteins"]:
            p["count"] = 16
            p["idr_beads"] = 5
            p["valence"] = 6
        c["interactions"] = [p for p in c["interactions"] if p["a"] in ("srrm2", "npm1") and p["b"] in ("srrm2", "npm1")]
        c["simulation"]["confinement_radius"] = 9.0
    elif identifier == "epigenetic":
        c["name"] = "Reader–writer chromatin"
        c["proteins"] = [p for p in c["proteins"] if p["id"] in ("hp1", "writer")]
        c["interactions"] = [p for p in c["interactions"] if p["a"] == "hp1"]
        c["bodies"] = []
        c["genes"] = []
        c["cohesin"]["enabled"] = False
    elif identifier == "extrusion":
        c["name"] = "Cohesin and gene mechanics"
        c["proteins"] = []
        c["interactions"] = []
        c["bodies"] = []
        c["cohesin"]["count"] = 5
        c["genes"][0]["activator_species"] = None
    elif identifier == "twenty_mb":
        c["name"] = "20 Mb chromatin"
        c["simulation"]["confinement_radius"] = 20.0
        c["simulation"]["steps_per_frame"] = 10
        c["chromatin"].update(
            beads=2000, bp_per_bead=10000, representation="coarse",
            initial_marks=[
                {"start": 80, "end": 249, "mark": "H3K9me3"},
                {"start": 720, "end": 899, "mark": "H3K9me3"},
                {"start": 1450, "end": 1619, "mark": "H3K9me3"},
                {"start": 320, "end": 359, "mark": "H3K27ac"},
                {"start": 500, "end": 539, "mark": "H3K27ac"},
                {"start": 1050, "end": 1099, "mark": "H3K27ac"},
                {"start": 1250, "end": 1289, "mark": "H3K27ac"},
                {"start": 1750, "end": 1789, "mark": "H3K27ac"},
            ],
            barriers=[
                {"bead": 300, "direction": "right"}, {"bead": 650, "direction": "left"},
                {"bead": 1000, "direction": "right"}, {"bead": 1350, "direction": "left"},
                {"bead": 1700, "direction": "right"}, {"bead": 1900, "direction": "left"},
            ],
        )
        counts = {"hp1": 60, "writer": 24, "srrm2": 20, "npm1": 20,
                  "activator": 50, "p300": 20}
        for protein in c["proteins"]:
            protein["count"] = counts[protein["id"]]
        c["cohesin"]["count"] = 24
        c["bodies"][0].update(center=[-6.0, 3.0, 0.0], radius=4.0)
        c["bodies"][1].update(center=[6.0, -3.0, 0.0], radius=4.0)
        gene_template = c["genes"][0]
        c["genes"] = []
        for letter, start, end in [("a", 330, 341), ("b", 508, 515),
                                   ("c", 1060, 1074), ("d", 1260, 1269),
                                   ("e", 1760, 1779), ("f", 760, 774)]:
            gene = copy.deepcopy(gene_template)
            gene.update(id="gene_" + letter, name="Gene " + letter.upper(),
                        start=start, end=end)
            if letter == "f":
                gene.update(name="Gene F · repressed region", required_mark=None)
            c["genes"].append(gene)
    elif identifier in ("regulatory_20mb", "nucleosome_locus"):
        if identifier == "regulatory_20mb":
            c = preset_config("twenty_mb")
            c["name"] = "20 Mb regulatory landscape"
            c["chromatin"]["representation"] = "coarse"
        else:
            c["name"] = "80 kb nucleosome-unit locus"
            c["simulation"]["confinement_radius"] = 13.0
            c["chromatin"].update(
                beads=400, bp_per_bead=200, representation="nucleosome_unit",
                initial_marks=[{"start": 20, "end": 69, "mark": "H3K9me3"},
                               {"start": 110, "end": 159, "mark": "H3K27ac"},
                               {"start": 260, "end": 299, "mark": "H3K27ac"}],
                barriers=[{"bead": 80, "direction": "right"},
                          {"bead": 210, "direction": "left"},
                          {"bead": 240, "direction": "right"},
                          {"bead": 350, "direction": "left"}])
            template = c["genes"][0]
            c["genes"] = [dict(copy.deepcopy(template), id="gene_a", name="Gene A", start=140, end=199),
                          dict(copy.deepcopy(template), id="gene_b", name="Gene B", start=280, end=329)]
            c["cohesin"]["count"] = 6
        c["chromatin"]["state_interactions"] = [
            {"a": "H3K9me3", "b": "H3K9me3", "strength": 0.5, "radius": 1.5, "min_separation": 3}]
        c["interactions"].append({"a": "activator", "b": "p300", "strength": 2.0,
                                   "on_rate": 1.2, "off_rate": 0.4, "radius": 1.1})
        c["regulatory_regions"] = []
        for gene in c["genes"]:
            for kind, start, end in (("enhancer", gene["start"] - 20, gene["start"] - 18),
                                     ("promoter", gene["start"], gene["start"])):
                c["regulatory_regions"].append({
                    "id": gene["id"] + "_" + kind, "name": gene["name"] + " " + kind,
                    "color": "#648dc2" if kind == "enhancer" else "#d6a34a",
                    "kind": kind, "start": start, "end": end, "target_gene": gene["id"],
                    "tf_species": "activator", "coactivator_species": "p300",
                    "tf_affinity_multiplier": 3.0, "activation_gain": 0.5,
                    "initiation_gain": 0.25, "coactivator_gain": 1.0,
                    "contact_radius": 1.5, "enabled": True})
    elif identifier in ("nucleosome_transcription", "transcription_20mb"):
        c = preset_config("nucleosome_locus" if identifier == "nucleosome_transcription" else "regulatory_20mb")
        c["name"] = "Nucleosome access & RNA · 80 kb" if identifier == "nucleosome_transcription" else "20 Mb transcription landscape"
        c["chromatin"]["nucleosomes"] = {
            "enabled": True, "initial_occupancy": 1.0,
            "initial_regions": [{"start": r["start"], "end": r["end"], "occupied": False}
                                for r in c["regulatory_regions"]],
            "eviction_rate": 0.01, "reassembly_rate": 0.05,
            "occupied_persistence_multiplier": 1.0, "vacant_persistence_multiplier": 0.5}
        c["transcription"] = {"enabled": True, "max_transcripts": 2000,
                              "rna_diffusion": 0.3, "mature_rna_diffusion": 0.15}
        for protein in c["proteins"]:
            protein["nucleosome_affinity"] = {"occupied": 1.0, "vacant": 1.0}
            protein["nucleosome_eviction_rate"] = 0.0
            protein["nucleosome_reassembly_rate"] = 0.0
            if protein["id"] == "activator":
                protein["nucleosome_affinity"] = {"occupied": 0.1, "vacant": 1.0}
            if protein["id"] in ("hp1", "writer"):
                protein["nucleosome_affinity"]["vacant"] = 0.0
        # A separate illustrative remodeler avoids attributing eviction to p300 itself.
        c["proteins"].append(_protein("remodeler", "TF-recruited remodeler", "#5e9dbe", 8,
            valence=2, chromatin_affinity={"unmodified": 0.05},
            nucleosome_affinity={"occupied": 1.0, "vacant": 0.2},
            nucleosome_eviction_rate=1.0, nucleosome_reassembly_rate=0.0))
        c["interactions"].append({"a": "activator", "b": "remodeler", "strength": 2,
                                  "on_rate": 1.2, "off_rate": .4, "radius": 1.1})
        # Enhancers recruit the remodeler; promoters retain the acetylating
        # coactivator. Each element still describes one physical interval.
        for r in c["regulatory_regions"]:
            if r["kind"] == "enhancer":
                r["coactivator_species"] = "remodeler"
        for gene in c["genes"]:
            gene.update(on_rate=1.5, off_rate=.2, initiation_rate=1.5,
                        required_mark=None, elongation_rate=20.0,
                        pause_rate=.1, resume_rate=1.0, occupied_elongation_multiplier=.5,
                        nucleosome_eviction_rate=.3)
    elif identifier == "nucleosome_access":
        c = default_config()
        c["name"] = "Live nucleosome access · 25.6 kb"
        c["simulation"].update(confinement_radius=6.5, steps_per_frame=25)
        c["chromatin"].update(beads=128, bp_per_bead=200, representation="nucleosome_unit",
            bond_length=.65, initial_marks=[{"start": 0, "end": 25, "mark": "H3K9me3"},
                                           {"start": 72, "end": 103, "mark": "H3K27ac"}],
            barriers=[{"bead": 42, "direction": "right"}, {"bead": 110, "direction": "left"}],
            nucleosomes={"enabled": True, "initial_occupancy": 1,
                "initial_regions": [{"start": 10, "end": 13, "occupied": False},
                                    {"start": 36, "end": 39, "occupied": False},
                                    {"start": 72, "end": 74, "occupied": False}],
                "eviction_rate": .015, "reassembly_rate": .08,
                "occupied_persistence_multiplier": 1, "vacant_persistence_multiplier": .5})
        c["proteins"] = [
            _protein("activator", "Open-site TF", "#d6a34a", 40, valence=2, on_rate=3, off_rate=1,
                     chromatin_affinity={"unmodified": 1, "H3K27ac": 2, "H3K9me3": .2},
                     nucleosome_affinity={"occupied": .05, "vacant": 1},
                     nucleosome_off_rate_multiplier={"occupied": 2, "vacant": .5}),
            _protein("pioneer", "Pioneer-like TF", "#5daf9a", 16, valence=1, on_rate=2, off_rate=.8,
                     chromatin_affinity={"unmodified": .8, "H3K27ac": 1},
                     nucleosome_affinity={"occupied": .8, "vacant": 1}),
            _protein("reader", "Nucleosome reader", "#9b81c7", 12, valence=2, on_rate=2, off_rate=.6,
                     chromatin_affinity={"unmodified": .2, "H3K9me3": 3},
                     nucleosome_affinity={"occupied": 1, "vacant": 0},
                     nucleosome_off_rate_multiplier={"occupied": 1, "vacant": 4}),
            _protein("remodeler", "Sliding / evicting remodeler", "#649dcc", 8, valence=2, on_rate=2, off_rate=.5,
                     chromatin_affinity={"unmodified": .3},
                     nucleosome_affinity={"occupied": 1, "vacant": .5},
                     nucleosome_eviction_rate=.3, nucleosome_reassembly_rate=.05,
                     nucleosome_sliding_rate=1.5)]
        c["interactions"] = [{"a": "activator", "b": "remodeler", "strength": 2,
                              "on_rate": 2, "off_rate": .5, "radius": 1.1}]
        c["bodies"] = []
        c["cohesin"].update(count=2)
        c["genes"] = [dict(c["genes"][0], start=72, end=103, required_mark=None,
                           elongation_rate=10, occupied_elongation_multiplier=.5,
                           nucleosome_eviction_rate=.1)]
        c["regulatory_regions"] = [
            {"id": kind, "name": "Gene A " + kind, "kind": kind, "start": start, "end": end,
             "color": "#649dcc" if kind == "enhancer" else "#d6a34a", "target_gene": "gene_a",
             "tf_species": "activator", "coactivator_species": "remodeler",
             "tf_affinity_multiplier": 3, "activation_gain": .5, "initiation_gain": .25,
             "coactivator_gain": 1, "contact_radius": 1.5, "enabled": True}
            for kind, start, end in (("enhancer", 36, 39), ("promoter", 72, 74))]
        c["transcription"] = {"enabled": True, "max_transcripts": 2000,
                              "rna_diffusion": .3, "mature_rna_diffusion": .15}
    elif identifier in ("manuscript_locus", "manuscript_20mb"):
        c = preset_config("nucleosome_transcription" if identifier == "manuscript_locus" else "transcription_20mb")
        c["name"] = "Manuscript hypotheses · " + ("80 kb nucleosome units" if identifier == "manuscript_locus" else "20 Mb coarse landscape")
        c["simulation"]["confinement_stiffness"] = 30.0
        # These named modules are controllable hypotheses, not a conversion of
        # SIF associations into measured rate constants or causal evidence.
        for identifier, name, color in [
                ("H3K4me1", "H3K4me1 · enhancer-associated", "#7fb486"),
                ("H3K36me3", "H3K36me3 · transcription-associated", "#4caaa3"),
                ("H3K27me3", "H3K27me3 · Polycomb-associated", "#9b82c3"),
                ("H2AK119ub1", "H2AK119ub1 · Polycomb-associated", "#bd86ac")]:
            c["marks"].append(dict(id=identifier, name=name, color=color,
                                   decay_rate=.02, spread_rate=.02, contact_radius=1.25))
        for region in c["regulatory_regions"]:
            if region["kind"] == "enhancer":
                c["chromatin"]["initial_marks"].append(dict(start=region["start"], end=region["end"], mark="H3K4me1"))
        n = c["chromatin"]["beads"]
        # A separate terminal domain provides a controllable repressive module.
        for mark in ("H3K27me3", "H2AK119ub1"):
            c["chromatin"]["initial_marks"].append(dict(start=int(.91*n), end=int(.97*n)-1, mark=mark))
        for gene in c["genes"]:
            c["chromatin"]["initial_marks"].append(dict(start=gene["start"], end=gene["end"], mark="H3K36me3"))
            gene["body_responses"] = {
                "speckle": {"activation_multiplier": 1.5, "initiation_multiplier": 1.0},
                "nucleolus": {"activation_multiplier": .7, "initiation_multiplier": 1.0}}
        c["proteins"].extend([
            _protein("hdac", "HDAC-like eraser", "#d18d6b", 4, valence=2,
                     eraser_mark="H3K27ac", catalytic_rate=.3,
                     chromatin_affinity={"unmodified": .1, "H3K27ac": 1.5}),
            _protein("prc2", "PRC2-like writer", "#9b82c3", 4, valence=2,
                     writer_mark="H3K27me3", catalytic_rate=.3,
                     chromatin_affinity={"unmodified": .05, "H3K27me3": 2}),
            _protein("prc1", "PRC1-like writer", "#bd86ac", 4, valence=3,
                     writer_mark="H2AK119ub1", catalytic_rate=.3,
                     chromatin_affinity={"unmodified": .05, "H3K27me3": 2, "H2AK119ub1": 1})])
        c["chromatin"]["state_interactions"].append(
            dict(a="H3K27me3", b="H3K27me3", strength=.3, radius=1.5, min_separation=3))
    elif identifier == "jusuf2026_1kb":
        c = jusuf2026_config(ep_attraction="default")
    elif identifier == "jusuf2026_1kb_published":
        c = jusuf2026_config(ep_attraction="published")
        c["name"] = "Jusuf 2026 polymer · published E-P stickiness"
    elif identifier == "coarse_1kb":
        c = coarse_1kb_config()
    elif identifier == "sox2_locus_1kb":
        from .loci import sox2_locus_config          # loci imports this module
        c = sox2_locus_config(extrusion=True, regulation=True)
    elif identifier == "phase_separation":
        # Coarse condensate: each protein is one bead; scaffolds attract each
        # other and clients attract scaffolds through smooth pair wells (kT).
        # No discrete bonds, chromatin binding, marks, genes or cohesin, so the
        # whole model runs on the native GPU engine.
        c["name"] = "Phase separation · 80 kb"
        c["simulation"].update(confinement_radius=12.0, steps_per_frame=25)
        c["chromatin"].update(beads=400, bp_per_bead=200, representation="nucleosome_unit",
                              initial_marks=[], barriers=[])
        c["marks"] = []
        c["proteins"] = [
            _protein("scaffold", "Condensate scaffold", "#399c97", 600, valence=1, diffusion=0.5, radius=0.3,
                     chromatin_affinity={"unmodified": 0.0}, on_rate=0.0, off_rate=0.0, catalytic_rate=0.0),
            _protein("client", "Client", "#d6a34a", 150, valence=1, diffusion=0.5, radius=0.3,
                     chromatin_affinity={"unmodified": 0.0}, on_rate=0.0, off_rate=0.0, catalytic_rate=0.0)]
        c["interactions"] = [
            {"a": "scaffold", "b": "scaffold", "mode": "attraction", "strength": PHASE_SEPARATION_DEPTH, "radius": 1.0},
            {"a": "client", "b": "scaffold", "mode": "attraction", "strength": 0.6 * PHASE_SEPARATION_DEPTH, "radius": 1.0}]
        c["bodies"] = []
        c["genes"] = []
        c["cohesin"] = {"enabled": False, "count": 0, "step_rate": 0, "off_rate": 0, "spring_k": 0}
    else:
        raise KeyError(identifier)
    return c


# Jusuf et al. (2026) Nat. Struct. Mol. Biol., doi:10.1038/s41594-026-01819-2.
# Values copied from the authors' simulation script
# ahansenlab/AbsQuant_analysis_code, scripts/polysim/
# 3D_polysim_with_loopextr_with_EP_3kBT.py (MIT licence). Their chain is
# 70,000 monomers at 1 kb: 35 copies of one 2,000-monomer (2 Mb) unit with the
# CTCF sites and enhancer/promoter ("sticky") elements below. Monomer indices
# are within the unit. The mapping to this engine is in docs/JUSUF2026.md.
JUSUF2026 = {
    "unit_monomers": 2000, "bp_per_monomer": 1000,
    # CTCF_sites_R stall left-moving legs (left loop anchors); CTCF_sites_L
    # stall right-moving legs (right anchors). Values are capture probabilities.
    "ctcf_left_anchor": {200: 0.9, 330: 0.3, 724: 0.95, 1425: 0.4, 1433: 0.3, 1604: 0.4},
    "ctcf_right_anchor": {574: 0.6, 694: 0.8, 866: 0.95, 1241: 0.1, 1390: 0.6, 1580: 0.6, 1752: 0.8, 1800: 0.1},
    "sticky_elements": [250, 372, 540, 745, 775, 833, 961, 1202, 1330, 1640, 1722],
    "ep_attraction_kT": 3.0, "attraction_radius": 2.0,
    "repulsion_kT": 3.0, "repulsion_radius": 1.05,
    "bond_length": 1.0, "bond_wiggle": 0.1, "angle_k": 0.05,
    "volume_density": 0.3, "processivity_kb": 300, "separation_kb": 240,
    "extrusion": "two-sided",
}
# Nucleosome sites per 1 kb bead (about a 200 bp repeat length).
NUCLEOSOMES_PER_KB = 5
# Pair-well depth that makes the combined E-P pair minimum -3 kT with
# repulsion 6 (peak 3 kT) and radius 2: solved numerically (minimum at r = 0.82).
JUSUF2026_EP_STRENGTH = 4.8
# Capped depth, as a share of the depth the bounded soft core can balance at the well's radius
# (repulsion/2 * (bead diameter/radius)^3, see stability.py): 0.3 kT at radius 2 on the 1 kb chain.
JUSUF2026_EP_CAP_FRACTION = 0.8
JUSUF2026_EP_MODES = ("published", "capped")
# What the presets ``jusuf2026_1kb`` and ``coarse_1kb`` use. Changed from "published" to "capped"
# on 2026-12-26 (hub test in tools/calibration/ep-stickiness); set it back to restore the earlier
# presets exactly. ``jusuf2026_1kb_published`` keeps the published well under its own name.
JUSUF2026_EP_DEFAULT = "capped"


def jusuf2026_ep_rule(mode="published", *, bond_length=1.0, repulsion=None, bead_diameter=None):
    """The well between sticky enhancer/promoter beads of the Jusuf 2026 layout.

    ``published``: 4.8 kT at radius 2, the depth that reproduces the published pair minimum of
    -3 kT on this engine's soft core. It is 12.8 times the depth that core can balance: the 11
    beads, once together, did not separate in any test run (tools/calibration/ep-stickiness).

    ``capped``: ``JUSUF2026_EP_CAP_FRACTION`` of the collapse depth at the same radius (0.3 kT on
    the 1 kb chain; pair minimum about -0.17 kT). Bounded for any number of beads, and far weaker
    than the published stickiness.
    """
    if mode not in JUSUF2026_EP_MODES:
        raise ValueError(f"E-P attraction mode must be one of {JUSUF2026_EP_MODES}.")
    radius = JUSUF2026["attraction_radius"] * float(bond_length)
    strength = JUSUF2026_EP_STRENGTH
    if mode == "capped":
        core = 2.0 * JUSUF2026["repulsion_kT"] if repulsion is None else float(repulsion)
        diameter = float(bond_length) if bead_diameter is None else float(bead_diameter)
        strength = round(JUSUF2026_EP_CAP_FRACTION * core / 2.0 * (diameter / radius) ** 3, 6)
    return {"a": "EP", "b": "EP", "strength": strength, "radius": radius, "min_separation": 3}


def jusuf2026_ep_mode(ep_attraction):
    """``ep_attraction`` as given to the model builders -> "published", "capped" or None (no well).

    ``True`` keeps its earlier meaning, the published well, so that existing callers and recorded
    studies are unchanged. ``"default"`` is the presets' choice (``JUSUF2026_EP_DEFAULT``).
    """
    if ep_attraction is True:
        return "published"
    if ep_attraction in (False, None, "none"):
        return None
    if ep_attraction == "default":
        return JUSUF2026_EP_DEFAULT
    if ep_attraction in JUSUF2026_EP_MODES:
        return ep_attraction
    raise ValueError(f"ep_attraction must be True, False, 'default' or one of {JUSUF2026_EP_MODES}.")


def jusuf2026_config(start=0, end=2000, bp_per_bead=1000, mechanics="jusuf2026",
                     step_rate=None, cohesin=True, ep_attraction=True):
    """The Jusuf 2026 genomic layout on beads [start, end) of the 2 Mb unit.

    ep_attraction: the well between the sticky elements, see ``jusuf2026_ep_rule``. ``True`` or
    ``"published"`` (4.8 kT, pair minimum -3 kT), ``"capped"`` (below the soft core's collapse
    depth), ``"default"`` (what the presets use) or ``False``.


    mechanics="jusuf2026" maps the source polymer forces (1 kb beads).
    mechanics="nucleosome_unit" keeps this repository's 200 bp default
    mechanics and only transfers the genomic layout, so the two resolutions can
    be compared on the same locus. Feature positions scale by 1000/bp_per_bead
    and land on the central sub-bead. Extruder count and processivity are kept
    per genomic length; step_rate is a reduced-unit speed (no fitted clock).
    """
    src = JUSUF2026
    scale = src["bp_per_monomer"] // bp_per_bead
    if scale < 1 or src["bp_per_monomer"] % bp_per_bead:
        raise ValueError("bp_per_bead must divide 1000.")
    span = end - start
    beads = span * scale

    def at(monomer):
        return (monomer - start) * scale + scale // 2

    c = default_config()
    c["name"] = f"Jusuf 2026 polymer · {span * src['bp_per_monomer'] // 1000:,} kb at {bp_per_bead:,} bp"
    c["proteins"], c["interactions"], c["bodies"], c["genes"] = [], [], [], []
    c["marks"] = [{"id": "EP", "name": "Enhancer/promoter element (sticky)", "color": "#d6a34a",
                   "decay_rate": 0.0, "spread_rate": 0.0, "contact_radius": 1.25}]
    chrom = c["chromatin"]
    chrom.update(beads=beads, bp_per_bead=bp_per_bead,
                 initial_marks=[{"start": at(m), "end": at(m), "mark": "EP"}
                                for m in src["sticky_elements"] if start <= m < end],
                 barriers=[{"bead": at(m), "direction": "left", "stall_probability": p}
                           for m, p in src["ctcf_left_anchor"].items() if start <= m < end]
                 + [{"bead": at(m), "direction": "right", "stall_probability": p}
                    for m, p in src["ctcf_right_anchor"].items() if start <= m < end])
    if mechanics == "jusuf2026":
        if bp_per_bead != 1000:
            raise ValueError("The Jusuf 2026 mechanics are defined for 1 kb beads.")
        chrom.update(representation="coarse", bond_length=1.0,
                     # polychrom harmonic bond: U = kT (r - 1)^2 / 0.1^2, i.e. k = 2 / wiggle^2.
                     bond_k=round(2.0 / src["bond_wiggle"] ** 2, 6),
                     # polychrom angle force k = 0.05 kT; this engine's bending
                     # energy is (persistence/bond_length) (1 - cos), equal for small angles.
                     persistence_length=src["angle_k"],
                     # this engine's soft core peaks at repulsion/2 at r = 0.
                     repulsion=2.0 * src["repulsion_kT"], diffusion=0.08)
        # Sphere holding the chain at volume density 0.3 (polychrom
        # spherical_confinement(density=0.3)); its wall is linear with slope
        # 1 kT per bead diameter, here a harmonic wall with the same force at
        # one diameter of penetration.
        radius = (3 * span / (4 * math.pi * src["volume_density"])) ** (1 / 3)
        c["simulation"].update(dt=0.004, steps_per_frame=25, confinement_radius=round(radius, 3),
                               confinement_stiffness=1.0)
        speed = 0.02 if step_rate is None else step_rate
    elif mechanics == "nucleosome_unit":
        chrom["representation"] = "nucleosome_unit"
        # Same genomic volume fraction is not defined without a length map;
        # keep the default bead packing (beads per confinement volume) of the
        # 1 kb model in this model's own units.
        radius = (3 * beads * (chrom["bond_length"] ** 3) / (4 * math.pi * src["volume_density"])) ** (1 / 3)
        c["simulation"].update(confinement_radius=round(radius, 3))
        speed = 0.02 if step_rate is None else step_rate
    else:
        raise ValueError("mechanics must be jusuf2026 or nucleosome_unit.")
    mode = jusuf2026_ep_mode(ep_attraction)
    if mode:
        chrom["state_interactions"] = [jusuf2026_ep_rule(mode, bond_length=chrom["bond_length"],
                                                         repulsion=chrom["repulsion"],
                                                         bead_diameter=chrom.get("bead_diameter"))]
    # Processivity is the mean loop (both legs): each leg moves processivity/2
    # on average before unloading, so off_rate = step_rate / (processivity/2 in beads).
    legs = src["processivity_kb"] * 1000 // 2 // bp_per_bead
    count = max(1, int(round(span * src["bp_per_monomer"] / (src["separation_kb"] * 1000))))
    c["cohesin"] = {"enabled": bool(cohesin), "count": count if cohesin else 0,
                    "step_rate": speed if cohesin else 0, "off_rate": speed / legs if cohesin else 0,
                    # Source extruder bond: rest 0.5, wiggle 0.2 (k = 50). This
                    # engine's extruder spring rests at bond_length and is capped
                    # at 20, so the stiffest allowed value is used.
                    "spring_k": 20.0 if mechanics == "jusuf2026" else c["cohesin"]["spring_k"]}
    return c


# Bead-interior correction for an HP1-like reader at 5 sites per 1 kb bead, per count
# class "vacant,unmodified,H3K9me3": (capture factor, release factor) on the engine's per-site
# rule, 1 at a fully marked bead. Fitted 2026-12-06 against the nucleosome-resolution
# reference (tools/calibration/bead-interior/engine_table.py, lookup method), with
# the reference reader's unmodified affinity 0.05 and release x1.6.
HP1_BEAD_RATES_K5 = {"kinds": ["vacant", "unmodified", "H3K9me3"], "classes": {k: {"on": v[0], "off": v[1]} for k, v in {
    "4,1,0": (1.6016, 1.919), "3,2,0": (1.7313, 1.8084), "2,3,0": (1.7079, 1.7811), "1,4,0": (1.6453, 1.6822), "0,5,0": (1.8787, 1.6092), "4,0,1": (1.3644, 1.404), "3,1,1": (1.3905, 1.4108), "2,2,1": (1.3506, 1.3997), "1,3,1": (1.3868, 1.4165), "0,4,1": (1.3208, 1.471), "3,0,2": (1.2343, 1.269), "2,1,2": (1.2424, 1.2774), "1,2,2": (1.251, 1.2736), "0,3,2": (1.2316, 1.2976), "2,0,3": (1.1336, 1.1568), "1,1,3": (1.1494, 1.1579), "0,2,3": (1.1517, 1.1708), "1,0,4": (1.0403, 1.0621), "0,1,4": (1.0563, 1.0754), "0,0,5": (1.0, 1.0)}.items()}}
# Same calibration for the Sox2-like TF (kinds vacant, unmodified, H3K9me3; 1 at five
# nucleosome-free sites) and p300 (kinds unmodified, H3K27ac; 1 at five H3K27ac sites),
# from tools/calibration/bead-interior/class_analysis.py (run 2026-12-06b, hazard 0.8).
ACTIVATOR_BEAD_RATES_K5 = {"kinds": ["vacant", "unmodified", "H3K9me3"], "classes": {k: {"on": v[0], "off": v[1]} for k, v in {
    "0,0,5": (1.573, 2.241), "0,1,4": (1.725, 1.814), "0,2,3": (1.915, 1.693), "0,3,2": (1.637, 1.688), "0,4,1": (1.648, 1.703), "0,5,0": (1.597, 1.718), "1,0,4": (1.425, 1.461), "1,1,3": (1.352, 1.438), "1,2,2": (1.332, 1.433), "1,3,1": (1.377, 1.451), "1,4,0": (1.393, 1.424), "2,0,3": (1.216, 1.301), "2,1,2": (1.324, 1.293), "2,2,1": (1.253, 1.276), "2,3,0": (1.222, 1.299), "3,0,2": (1.191, 1.153), "3,1,1": (1.14, 1.184), "3,2,0": (1.092, 1.216), "4,0,1": (1.063, 1.133), "4,1,0": (1.079, 1.084), "5,0,0": (1.0, 1.0)}.items()}}

P300_BEAD_RATES_K5 = {"kinds": ["unmodified", "H3K27ac"], "classes": {k: {"on": v[0], "off": v[1]} for k, v in {
    "0,5": (1.0, 1.0), "1,4": (1.095, 1.061), "2,3": (1.098, 1.115), "3,2": (1.183, 1.154), "4,1": (1.297, 1.253), "5,0": (1.372, 1.343)}.items()}}
# Mark-spreading factor on the 1/K donor weights at 5 sites per bead (same calibration).
INTERIOR_SPREAD_FACTOR_K5 = 1.72


def coarse_1kb_config(ep_attraction="default"):
    """The main 1 kb model: Jusuf 2026 baseline plus explicit regulation.

    ep_attraction: as in ``jusuf2026_config``; ``"published"`` restores the 4.8 kT well this
    model had until 2026-12-26.

    Every bead holds NUCLEOSOMES_PER_KB nucleosome sites (200 bp repeat).
    Marks, occupancy and factor binding are per site; forces are per bead and
    attraction wells are weighted by the marked fraction and summed. Protein,
    mark and gene rates are illustrative placeholders, not calibrated values.
    """
    c = jusuf2026_config(ep_attraction=ep_attraction)
    c["name"] = "1 kb working model · 2 Mb"
    chrom = c["chromatin"]
    chrom["nucleosomes_per_bead"] = NUCLEOSOMES_PER_KB
    chrom["state_interaction_combination"] = "sum"
    chrom.setdefault("state_interactions", [])
    gene = {"id": "gene_a", "name": "Gene A", "start": 776, "end": 800,
            "on_rate": 0.3, "off_rate": 0.2, "initiation_rate": 1.0, "elongation_rate": 3.0,
            "processing_rate": 0.5, "rna_decay_rate": 0.03, "activator_species": "activator",
            "required_mark": "H3K27ac", "repressive_mark": "H3K9me3", "speckle_gain": 1.0,
            "persistence_multiplier": 1.0}
    c["genes"] = [gene]
    c["marks"] += [
        {"id": "H3K9me3", "name": "H3K9me3", "color": "#8064b0", "decay_rate": 0.002, "spread_rate": 0.02, "contact_radius": 1.5,
         "interior_spread_factor": INTERIOR_SPREAD_FACTOR_K5},
        {"id": "H3K27ac", "name": "H3K27ac", "color": "#dfaa49", "decay_rate": 0.01, "spread_rate": 0.0, "contact_radius": 1.5,
         "interior_spread_factor": INTERIOR_SPREAD_FACTOR_K5}]
    chrom["initial_marks"] += [{"start": 1250, "end": 1399, "mark": "H3K9me3"},
                               {"start": 743, "end": 747, "mark": "H3K27ac"},
                               {"start": 773, "end": 777, "mark": "H3K27ac"}]
    chrom["state_interactions"].append({"a": "H3K9me3", "b": "H3K9me3", "strength": 0.5,
                                        "radius": 1.5, "min_separation": 3})
    # Open (vacant) sites at the enhancer and promoter; elsewhere occupied.
    regions = [("enhancer", 744, 746), ("promoter", 775, 777)]
    chrom["nucleosomes"] = {"enabled": True, "initial_occupancy": 1.0,
                            "initial_regions": [{"start": a, "end": b, "occupied": False} for _, a, b in regions],
                            "eviction_rate": 0.002, "reassembly_rate": 0.02,
                            "occupied_persistence_multiplier": 1.0, "vacant_persistence_multiplier": 1.0}
    c["regulatory_regions"] = [
        {"id": "gene_a_" + kind, "name": "Gene A " + kind, "color": "#648dc2" if kind == "enhancer" else "#d6a34a",
         "kind": kind, "start": a, "end": b, "target_gene": "gene_a", "tf_species": "activator",
         "coactivator_species": "p300", "tf_affinity_multiplier": 3.0, "activation_gain": 0.5,
         "initiation_gain": 0.25, "coactivator_gain": 1.0, "contact_radius": 1.5, "enabled": True}
        for kind, a, b in regions]
    # Per-site hazards (a bead's encounter hazard is the sum over its sites). Relative
    # affinities and release factors follow the literature where it exists (sources and
    # assumptions in tools/calibration/bead-interior/species.py, 2026-12-06):
    # HP1alpha, Kilic et al. 2015 (unmodified 0.05 of H3K9me3, release x1.6); Sox2-like TF,
    # Chen et al. 2014 and Li et al. 2019 (nucleosomal sites x0.1 association, release
    # unchanged; H3K9me3 a further x0.1, Soufi et al. 2012; no H3K27ac reading); p300,
    # Ferrie et al. 2023 (recruited mainly by TFs; bromodomain preference x2, assumed).
    c["proteins"] = [
        _protein("activator", "Transcription factor (Sox2-like)", "#d6a34a", 24, valence=2, diffusion=0.8, on_rate=0.25,
                 chromatin_affinity={"unmodified": 0.2, "H3K9me3": 0.02},
                 nucleosome_affinity={"occupied": 0.1, "vacant": 1.0}),
        _protein("p300", "Coactivator (H3K27ac writer)", "#bfa357", 8, writer_mark="H3K27ac", on_rate=0.25,
                 chromatin_affinity={"unmodified": 0.5, "H3K27ac": 1.0}, catalytic_rate=0.5),
        _protein("hp1", "HP1-like reader", "#8d71bc", 40, on_rate=0.25, writer_mark="H3K9me3", catalytic_rate=0.05,
                 chromatin_affinity={"unmodified": 0.2, "H3K9me3": 4.0}, mark_off_rate_multiplier={"unmodified": 1.6},
                 nucleosome_affinity={"occupied": 1.0, "vacant": 0.0})]
    c["proteins"][-1]["bead_rate_table"] = copy.deepcopy(HP1_BEAD_RATES_K5)
    c["proteins"][0]["bead_rate_table"] = copy.deepcopy(ACTIVATOR_BEAD_RATES_K5)
    c["proteins"][1]["bead_rate_table"] = copy.deepcopy(P300_BEAD_RATES_K5)
    c["interactions"] = [{"a": "activator", "b": "p300", "strength": 2.0, "on_rate": 1.2, "off_rate": 0.4, "radius": 1.1},
                         {"a": "hp1", "b": "hp1", "strength": 4.0, "on_rate": 1.2, "off_rate": 0.35, "radius": 1.1}]
    c["transcription"] = {"enabled": True, "max_transcripts": 2000, "rna_diffusion": 0.3, "mature_rna_diffusion": 0.15}
    return c


class ConfigError(ValueError):
    def __init__(self, errors):
        self.errors = errors
        super().__init__("; ".join(errors))


def validate_config(config):
    """Return a complete report; malformed input never reaches the integrator."""
    errors = []
    warnings = list(LIMITATIONS)
    if not isinstance(config, dict):
        return {"valid": False, "errors": ["Configuration must be a JSON object."],
                "warnings": [], "particle_count": 0, "genomic_span_bp": None}

    if "calibration" in config:
        from .calibration import validate_profile, config_fingerprint
        try:
            profile = validate_profile(config["calibration"])
            if profile["status"] != "fitted":
                warnings.append("Physical mapping status: " + profile["status"] + ". This is not an accepted experimental clock.")
            if profile.get("baseline_fingerprint") != config_fingerprint(config):
                warnings.append("This model differs from the calibration baseline. The original clock is retained for comparison; review the changes before interpreting physical values.")
        except (ValueError, TypeError, OverflowError) as exc:
            errors.append("calibration: " + str(exc))
    else:
        warnings.append("No physical length/time mapping is attached. Times and diffusion coefficients cannot yet be read as biological seconds or micrometers squared per second.")

    def obj(value, path):
        if not isinstance(value, dict):
            errors.append(path + " must be an object.")
            return {}
        return value

    def arr(value, path, limit):
        if not isinstance(value, list):
            errors.append(path + " must be a list.")
            return []
        if len(value) > limit:
            errors.append(f"{path} exceeds the prototype limit of {limit} entries.")
        return value[:limit]

    def number(value, path, low=0.0, high=100.0, integer=False):
        try:
            finite = isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)
        except OverflowError:
            finite = False
        if not finite:
            errors.append(path + " must be a finite number.")
            return low
        if not low <= value <= high or (integer and value != int(value)):
            errors.append(f"{path} must be {'an integer ' if integer else ''}between {low} and {high}.")
        return min(high, max(low, value))

    def text(value, path, length=120):
        if not isinstance(value, str) or not value.strip() or len(value) > length:
            errors.append(f"{path} must be nonempty text of at most {length} characters.")

    def identity(items, path):
        ids = set()
        for k, item in enumerate(items):
            item = obj(item, f"{path}[{k}]")
            key = item.get("id")
            if not isinstance(key, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,47}", key):
                errors.append(f"{path}[{k}].id must be a short identifier beginning with a letter.")
                continue
            if key in ids:
                errors.append(f"Duplicate {path} identifier: {key}.")
            ids.add(key)
            text(item.get("name"), f"{path}[{k}].name")
            if path != "genes" and not re.fullmatch(r"#[0-9a-fA-F]{6}", str(item.get("color", ""))):
                errors.append(f"{path}[{k}].color must be a six-digit hexadecimal color.")
        return ids

    if config.get("version") != "0.1":
        errors.append("Unsupported version; expected 0.1.")
    text(config.get("name"), "name")
    number(config.get("seed"), "seed", 0, 2**32 - 1, True)
    sim = obj(config.get("simulation"), "simulation")
    number(sim.get("dt"), "simulation.dt", 0.00001, 0.01)
    number(sim.get("steps_per_frame"), "simulation.steps_per_frame", 1, 100, True)
    boundary = number(sim.get("confinement_radius"), "simulation.confinement_radius", 3, 100)
    wall_stiffness = number(sim.get("confinement_stiffness", 30), "simulation.confinement_stiffness", 0, 200)
    if wall_stiffness == 0:
        warnings.append("Confinement force is disabled. The radius remains an initialization/reference scale; particles can diffuse away from it.")
    chrom = obj(config.get("chromatin"), "chromatin")
    if chrom.get("representation", "coarse") not in ("coarse", "nucleosome_unit"):
        errors.append("chromatin.representation must be coarse or nucleosome_unit.")
    n = number(chrom.get("beads"), "chromatin.beads", 8, HARD_BEAD_LIMIT, True)
    if n > MAX_CHROMATIN_BEADS:
        warnings.append(f"Large model: {int(n):,} chromatin beads (live CPU engine was sized for {MAX_CHROMATIN_BEADS:,}). "
                        "Expect slow steps on the CPU engine; use the GPU engine where the model allows it.")
    bp_per_bead = number(chrom.get("bp_per_bead"), "chromatin.bp_per_bead", 1, 1000000, True)
    if "holds" in sim:
        # A hold keeps one chromatin bead near a point: no force within the radius, a spring beyond it.
        for index, hold in enumerate(arr(sim["holds"], "simulation.holds", 8)):
            path = f"simulation.holds[{index}]"
            hold = obj(hold, path)
            number(hold.get("bead"), path + ".bead", 0, max(0, int(n) - 1), True)
            number(hold.get("radius"), path + ".radius", 0, 100)
            number(hold.get("stiffness"), path + ".stiffness", 0, 50)
            center = hold.get("center", [0.0, 0.0, 0.0])
            if not isinstance(center, list) or len(center) != 3:
                errors.append(path + ".center must be a list of three numbers.")
            else:
                for axis, value in zip("xyz", center):
                    number(value, f"{path}.center.{axis}", -100, 100)
    raw_dimensions = (chrom.get("beads"), chrom.get("bp_per_bead"))
    genomic_span = None
    try:
        if all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
               and v >= 1 and v == int(v) for v in raw_dimensions):
            genomic_span = int(raw_dimensions[0]) * int(raw_dimensions[1])
    except (ValueError, OverflowError):
        pass
    if bp_per_bead > 1000:
        warnings.append(
            f"Coarse genomic resolution: each bead represents {bp_per_bead:,.0f} bp. "
            "Individual nucleosomes, promoters, and other sub-bead features are unresolved. "
            "Changing bp per bead does not calibrate or rescale diffusion, mechanics, or reaction rates."
        )
    if chrom.get("representation") == "nucleosome_unit":
        warnings.append("Nucleosome-unit representation labels one isotropic bead per chosen repeat. Wrapped DNA, core orientation, linker DNA and histone tails are not resolved; mechanics and rates require calibration.")
        if not 147 <= bp_per_bead <= 300:
            warnings.append("The chosen bp per nucleosome unit lies outside the illustrative 147–300 bp repeat range; check your intended mapping.")
    for field, low, high in [("bond_length", 0.2, 2), ("bond_k", 1, 200),
                             ("diffusion", 0, 2), ("persistence_length", 0, 20), ("repulsion", 0, 100)]:
        number(chrom.get(field), "chromatin." + field, low, high)
    if chrom.get("bead_diameter") is not None:        # optional; absent = bond_length (neighbours touch)
        number(chrom["bead_diameter"], "chromatin.bead_diameter", 0.2, 2)
    if chrom.get("self_attraction") is not None:      # optional uniform nucleosome-nucleosome well
        well = obj(chrom["self_attraction"], "chromatin.self_attraction")
        number(well.get("strength", 0), "chromatin.self_attraction.strength", 0, 10)
        number(well.get("range", 1.5), "chromatin.self_attraction.range", 1.05, 3)
    if chrom.get("binding_capacity") is not None:     # optional; absent = unlimited protein bonds per bead (per site with nucleosomes_per_bead > 1)
        number(chrom["binding_capacity"], "chromatin.binding_capacity", 1, 64, True)
    # Optional bead interior: K nucleosome sites per bead, each with its own
    # occupancy, marks and bound factors. Absent = 1 (a site is the bead).
    sites = number(chrom.get("nucleosomes_per_bead", 1), "chromatin.nucleosomes_per_bead", 1, 16, True)
    if isinstance(sites, (int, float)) and sites > 1:
        if bp_per_bead and bp_per_bead / sites < 147:
            warnings.append(f"{int(sites)} nucleosome sites in a {bp_per_bead:,.0f} bp bead leaves under 147 bp per site.")
        warnings.append("Bead interior: marks, occupancy and binding are tracked per nucleosome site inside each bead; "
                        "3D forces act on whole beads. How site states weight bead-level forces and encounter hazards "
                        "is a coarse-graining assumption to be calibrated against the nucleosome-resolution model.")
    if chrom.get("state_interaction_combination", "deepest") not in ("deepest", "sum"):
        errors.append("chromatin.state_interaction_combination must be deepest or sum.")
    marks = arr(config.get("marks"), "marks", 256)
    species = arr(config.get("proteins"), "proteins", 1024)
    genes = arr(config.get("genes"), "genes", MAX_GENES)
    bodies = arr(config.get("bodies"), "bodies", 12)
    mark_ids, species_ids = identity(marks, "marks"), identity(species, "proteins")
    if "unmodified" in mark_ids:
        errors.append("marks: unmodified is reserved for the absence of mark flags.")
    gene_ids = identity(genes, "genes")
    body_ids = identity(bodies, "bodies")

    def reference(value, choices, path, optional=False):
        if optional and value in (None, ""):
            return
        if not isinstance(value, str) or value not in choices:
            errors.append(f"{path} references an unknown identifier: {value!r}.")

    def affinities(value, choices, path, signed=False):
        for key, val in obj(value, path).items():
            reference(key, choices, path)
            number(val, path + "." + key, -20 if signed else 0, 20)

    def region(value, path):
        start = number(value.get("start"), path + ".start", 0, max(n-1, 0), True)
        end = number(value.get("end"), path + ".end", 0, max(n-1, 0), True)
        if start > end:
            errors.append(path + ": start must not exceed end.")

    if "nucleosomes" in chrom:
        nuc = obj(chrom["nucleosomes"], "chromatin.nucleosomes")
        if not isinstance(nuc.get("enabled", False), bool):
            errors.append("chromatin.nucleosomes.enabled must be boolean.")
        number(nuc.get("initial_occupancy", 1), "chromatin.nucleosomes.initial_occupancy", 0, 1)
        for field in ("eviction_rate", "reassembly_rate"):
            number(nuc.get(field, 0), "chromatin.nucleosomes." + field, 0, 20)
        for field, default in (("occupied_persistence_multiplier", 1), ("vacant_persistence_multiplier", .5)):
            number(nuc.get(field, default), "chromatin.nucleosomes." + field, 0, 5)
        for k, r in enumerate(arr(nuc.get("initial_regions", []), "chromatin.nucleosomes.initial_regions", 512)):
            path = f"chromatin.nucleosomes.initial_regions[{k}]"
            r = obj(r, path)
            region(r, path)
            if not isinstance(r.get("occupied"), bool):
                errors.append(path + ".occupied must be boolean.")
        if nuc.get("enabled"):
            warnings.append("Nucleosome eviction clears histone marks; reassembly starts unmarked. Occupancy changes affect new binding hazards, while existing protein tethers retain their off-rates.")
            if bp_per_bead / max(1, sites) > 300:
                warnings.append("Occupancy is an effective binary state of a coarse genomic bin at this resolution, not the occupancy of one physical nucleosome.")
    if "transcription" in config:
        tr = obj(config["transcription"], "transcription")
        if not isinstance(tr.get("enabled", False), bool):
            errors.append("transcription.enabled must be boolean.")
        number(tr.get("max_transcripts", 2000), "transcription.max_transcripts", 1, MAX_TRANSCRIPTS, True)
        for field, default in (("rna_diffusion", .3), ("mature_rna_diffusion", .15)):
            number(tr.get(field, default), "transcription." + field, 0, 5)
        if tr.get("enabled"):
            warnings.append("Individual RNA molecules are passive Brownian points. Nascent transcripts follow polymerases; released molecules diffuse without RNA–protein binding, steric interactions or RNA-chain forces. The live-transcript cap blocks new initiation and must remain inactive for quantitative interpretation.")

    for k, m in enumerate(marks):
        m = obj(m, f"marks[{k}]")
        for field in ("decay_rate", "spread_rate"):
            number(m.get(field), f"marks[{k}].{field}", 0, 10)
        number(m.get("contact_radius"), f"marks[{k}].contact_radius", 0.1, 5)
        if m.get("interior_spread_factor") is not None:   # optional, K > 1 only; absent = 1
            number(m["interior_spread_factor"], f"marks[{k}].interior_spread_factor", 0, 10)
    for k, r in enumerate(arr(chrom.get("initial_marks"), "chromatin.initial_marks", 512)):
        r = obj(r, f"initial_marks[{k}]")
        region(r, f"initial_marks[{k}]")
        reference(r.get("mark"), mark_ids, f"initial_marks[{k}].mark")
    for k, b in enumerate(arr(chrom.get("barriers"), "chromatin.barriers", 512)):
        b = obj(b, f"barriers[{k}]")
        number(b.get("bead"), f"barriers[{k}].bead", 0, n-1, True)
        if b.get("direction") not in ("left", "right", "both"):
            errors.append(f"barriers[{k}].direction must be left, right or both.")
        if "stall_probability" in b:      # optional; absent = impermeable (1)
            number(b["stall_probability"], f"barriers[{k}].stall_probability", 0, 1)
    state_pairs = set()
    for k, rule in enumerate(arr(chrom.get("state_interactions", []), "chromatin.state_interactions", 153)):
        path = f"chromatin.state_interactions[{k}]"
        rule = obj(rule, path)
        for side in ("a", "b"):
            reference(rule.get(side), mark_ids | {"unmodified"}, path + "." + side)
        pair = tuple(sorted([str(rule.get("a")), str(rule.get("b"))]))
        if pair in state_pairs:
            errors.append(path + " duplicates an existing symmetric chromatin-state pair.")
        state_pairs.add(pair)
        number(rule.get("strength"), path + ".strength", 0, 20)
        number(rule.get("radius"), path + ".radius", .2, 5)
        number(rule.get("min_separation", 3), path + ".min_separation", 1, max(1, int(n)), True)
    particle_count = n
    for k, p in enumerate(species):
        p = obj(p, f"proteins[{k}]")
        path = f"proteins[{k}]"
        count = number(p.get("count"), path + ".count", 0, HARD_BEAD_LIMIT, True)
        beads = number(p.get("idr_beads"), path + ".idr_beads", 2, MAX_PROTEIN_CHAIN_BEADS, True)
        number(p.get("valence"), path + ".valence", 0, 16, True)
        number(p.get("diffusion"), path + ".diffusion", 0, 5)
        number(p.get("radius"), path + ".radius", 0.1, 1)
        number(p.get("sticker_fraction"), path + ".sticker_fraction", 0, 1)
        for field in ("on_rate", "off_rate", "catalytic_rate"):
            number(p.get(field), path + "." + field, 0, 20)
        if p.get("representation") not in ("bead", "idr"):
            errors.append(path + ".representation must be bead or idr.")
        if p.get("pool", "explicit") not in ("explicit", "reservoir", "hybrid"):
            errors.append(path + ".pool must be explicit, reservoir or hybrid.")
        elif p.get("pool") in ("reservoir", "hybrid") and p.get("representation") == "idr":
            errors.append(path + ": a reservoir pool needs single-bead molecules (representation bead).")
        if "pool_release_distance" in p:
            number(p.get("pool_release_distance"), path + ".pool_release_distance", 0, 20)
        if "reservoir_capture_factor" in p:
            number(p.get("reservoir_capture_factor"), path + ".reservoir_capture_factor", 0, 2)
        particle_count += count * (beads if p.get("representation") == "idr" else 1)
        affinities(p.get("chromatin_affinity"), mark_ids | {"unmodified"}, path + ".chromatin_affinity")
        if "mark_off_rate_multiplier" in p:
            # Optional reader release factors: a mark can slow (<1) or speed (>1)
            # dissociation, not only change association. Same range as the
            # nucleosome release factors.
            for key, value in obj(p["mark_off_rate_multiplier"], path + ".mark_off_rate_multiplier").items():
                reference(key, mark_ids | {"unmodified"}, path + ".mark_off_rate_multiplier")
                number(value, path + ".mark_off_rate_multiplier." + str(key), 0, 1000)
        for field in ("nucleosome_affinity", "nucleosome_off_rate_multiplier"):
            if field in p:
                affinity = obj(p[field], path + "." + field)
                for key, value in affinity.items():
                    if key not in ("occupied", "vacant"):
                        errors.append(path + "." + field + " has an unknown occupancy state.")
                    # Release factors span the measured nucleosome effects on TF
                    # dissociation (up to ~1000-fold faster; Luo et al. 2014).
                    number(value, path + "." + field + "." + str(key), 0,
                           1000 if field == "nucleosome_off_rate_multiplier" else 20)
        for field in ("nucleosome_eviction_rate", "nucleosome_reassembly_rate", "nucleosome_sliding_rate"):
            number(p.get(field, 0), path + "." + field, 0, 20)
        if p.get("facilitated_dissociation"):
            # Optional: release speeds up with nearby free competitor molecules.
            fd = obj(p["facilitated_dissociation"], path + ".facilitated_dissociation")
            number(fd.get("rate"), path + ".facilitated_dissociation.rate", 0, 20)
            number(fd.get("radius"), path + ".facilitated_dissociation.radius", 0.1, 5)
            competitors = arr(fd.get("competitors"), path + ".facilitated_dissociation.competitors", 32)
            if not competitors:
                errors.append(path + ".facilitated_dissociation.competitors must name at least one species.")
            for c_id in competitors:
                reference(c_id, species_ids, path + ".facilitated_dissociation.competitors")
        if p.get("bead_rate_table"):
            # Optional calibrated bead-interior correction (count class of site kinds -> capture/release factors).
            table = obj(p["bead_rate_table"], path + ".bead_rate_table")
            kinds = arr(table.get("kinds"), path + ".bead_rate_table.kinds", 8)
            for kind in kinds:
                reference(kind, mark_ids | {"unmodified", "vacant"}, path + ".bead_rate_table.kinds")
            for key, value in obj(table.get("classes"), path + ".bead_rate_table.classes").items():
                parts = str(key).split(",")
                if len(parts) != len(kinds) or not all(x.strip().isdigit() for x in parts):
                    errors.append(f"{path}.bead_rate_table.classes keys must be one count per kind: {key!r}.")
                for factor in ("on", "off"):
                    number(obj(value, f"{path}.bead_rate_table.classes.{key}").get(factor, 1),
                           f"{path}.bead_rate_table.classes.{key}.{factor}", 0, 100)
        for field in ("writer_mark", "eraser_mark"):
            reference(p.get(field), mark_ids, path + "." + field, True)
    if particle_count > MAX_PARTICLES:
        warnings.append(f"Large model: {int(particle_count):,} particles (live CPU engine and 3D view were sized for {MAX_PARTICLES:,}). "
                        "Expect slow steps on the CPU engine and use a thinned display.")
    pair_keys = set()
    for k, r in enumerate(arr(config.get("interactions"), "interactions", 528)):
        r = obj(r, f"interactions[{k}]")
        path = f"interactions[{k}]"
        for side in ("a", "b"):
            reference(r.get(side), species_ids, path + "." + side)
        pair = tuple(sorted([str(r.get("a")), str(r.get("b"))]))
        if pair in pair_keys:
            errors.append(path + " duplicates an existing symmetric species pair.")
        pair_keys.add(pair)
        mode = r.get("mode", "bonds")
        if mode not in ("bonds", "attraction"):
            errors.append(path + ".mode must be bonds or attraction.")
        if mode == "attraction":
            # A flat-bottomed pair well between sticker beads: depth `strength` (kT)
            # at contact, smoothly zero at `radius`; no discrete bonds, so
            # association rates must be absent or zero.
            number(r.get("strength"), path + ".strength", 0, 20)
            reach = number(r.get("radius"), path + ".radius", 0.2, 5)
            radii = {str(p.get("id")): p.get("radius", 0.3) for p in species if isinstance(p, dict)}
            try:
                contact = float(radii.get(str(r.get("a")), 0)) + float(radii.get(str(r.get("b")), 0))
            except (TypeError, ValueError):
                contact = 0.0
            if reach <= contact:
                errors.append(f"{path}.radius must exceed the contact distance of the two species ({contact:g}).")
            for field in ("on_rate", "off_rate"):
                if number(r.get(field, 0), path + "." + field, 0, 20) not in (0, None):
                    errors.append(path + "." + field + " must be 0 in attraction mode (no discrete bonds).")
        else:
            for field, low, high in [("strength", 0, 20), ("on_rate", 0, 20), ("off_rate", 0, 20), ("radius", 0.2, 5)]:
                number(r.get(field), path + "." + field, low, high)
    if any(r.get("mode") == "attraction" for r in config.get("interactions") or [] if isinstance(r, dict)):
        warnings.append("Attraction-mode interactions are a smooth pair well between sticker beads (depth at contact in kT). "
                        "Dense clusters are phase separation only if they coexist with a dilute phase, appear above a "
                        "threshold concentration and exchange molecules; the well depth is not a measured affinity.")
    for k, b in enumerate(bodies):
        b = obj(b, f"bodies[{k}]")
        path = f"bodies[{k}]"
        center = arr(b.get("center"), path + ".center", 3)
        if len(center) != 3:
            errors.append(path + ".center must contain three coordinates.")
        for coord in center:
            number(coord, path + ".center", -100, 100)
        radius = number(b.get("radius"), path + ".radius", 0.2, 20)
        if len(center) == 3 and all(isinstance(v, (int, float)) and -100 <= v <= 100 for v in center):
            if math.sqrt(sum(v*v for v in center)) + radius > boundary:
                warnings.append(b.get("name", path) + " extends beyond the confinement boundary.")
        number(b.get("strength"), path + ".strength", 0, 20)
        number(b.get("chromatin_affinity"), path + ".chromatin_affinity", -20, 20)
        affinities(b.get("protein_affinity"), species_ids, path + ".protein_affinity", True)
        if b.get("kind") not in ("speckle", "nucleolus"):
            errors.append(path + ".kind must be speckle or nucleolus.")
        if not isinstance(b.get("enabled"), bool):
            errors.append(path + ".enabled must be boolean.")
    coh = obj(config.get("cohesin"), "cohesin")
    if not isinstance(coh.get("enabled"), bool):
        errors.append("cohesin.enabled must be boolean.")
    cohesin_count = number(coh.get("count"), "cohesin.count", 0, max(0, int(n)//2), True)
    if cohesin_count > MAX_COHESIN:
        warnings.append(f"Large model: {int(cohesin_count):,} cohesins (live CPU engine was sized for {MAX_COHESIN}).")
    for field in ("step_rate", "off_rate", "spring_k"):
        number(coh.get(field), "cohesin." + field, 0, 20)
    for k, g in enumerate(genes):
        g = obj(g, f"genes[{k}]")
        path = f"genes[{k}]"
        region(g, path)
        for field in ("on_rate", "off_rate", "initiation_rate", "processing_rate", "rna_decay_rate"):
            number(g.get(field), path + "." + field, 0, 20)
        number(g.get("elongation_rate"), path + ".elongation_rate", 0.01, 100)
        number(g.get("speckle_gain"), path + ".speckle_gain", 0, 20)
        number(g.get("persistence_multiplier"), path + ".persistence_multiplier", 0.1, 5)
        for field, default in (("pause_rate", 0), ("resume_rate", 1), ("nucleosome_eviction_rate", 0)):
            number(g.get(field, default), path + "." + field, 0, 20)
        number(g.get("occupied_elongation_multiplier", 1), path + ".occupied_elongation_multiplier", 0, 5)
        reference(g.get("activator_species"), species_ids, path + ".activator_species", True)
        reference(g.get("required_mark"), mark_ids, path + ".required_mark", True)
        reference(g.get("repressive_mark"), mark_ids, path + ".repressive_mark", True)
        for body_id, response in obj(g.get("body_responses", {}), path + ".body_responses").items():
            response_path = path + ".body_responses." + str(body_id)
            reference(body_id, body_ids, response_path)
            response = obj(response, response_path)
            if set(response) - {"activation_multiplier", "initiation_multiplier"}:
                errors.append(response_path + " accepts only activation_multiplier and initiation_multiplier.")
            for field in ("activation_multiplier", "initiation_multiplier"):
                number(response.get(field, 1), response_path + "." + field, .01, 20)
        if g.get("body_responses"):
            warnings.append(path + ": nuclear-body responses are prescribed proximity-dependent hypotheses, not measured SIF-to-rate mappings.")
    if "nucleus" in config:
        nucleus = obj(config["nucleus"], "nucleus")
        if not isinstance(nucleus.get("enabled", False), bool):
            errors.append("nucleus.enabled must be boolean.")
        radii = arr(nucleus.get("radii"), "nucleus.radii", 3)
        center = arr(nucleus.get("center", [0, 0, 0]), "nucleus.center", 3)
        if len(radii) != 3 or len(center) != 3:
            errors.append("nucleus.radii and nucleus.center need three values.")
        semi = [number(v, f"nucleus.radii[{k}]", 1, 2000) for k, v in enumerate(radii)]
        mid = [number(v, f"nucleus.center[{k}]", -2000, 2000) for k, v in enumerate(center)]
        number(nucleus.get("envelope_stiffness", 30), "nucleus.envelope_stiffness", 0, 200)
        if nucleus.get("enabled") and len(semi) == 3 and len(mid) == 3:
            scaled = math.sqrt(sum((m / a) ** 2 for m, a in zip(mid, semi)))
            if scaled > 0.9:
                errors.append("nucleus: the model origin (chromatin seed point) must lie inside the envelope, at most 0.9 of the way to the wall.")
            warnings.append("Nuclear envelope is a soft ellipsoidal wall; tethers are phenomenological anchor springs. No lamina proteins, pores or membrane mechanics are represented.")
        tethers = arr(nucleus.get("tethers", []), "nucleus.tethers", 128)
        identity(tethers, "nucleus.tethers")
        for k, t in enumerate(tethers):
            path = f"nucleus.tethers[{k}]"
            t = obj(t, path)
            region(t, path)
            if not isinstance(t.get("enabled", True), bool):
                errors.append(path + ".enabled must be boolean.")
            if t.get("anchor", "envelope") not in ("envelope", "body"):
                errors.append(path + ".anchor must be envelope or body.")
            if t.get("anchor") == "body":
                reference(t.get("body_id"), body_ids, path + ".body_id")
            for field, low, high, default in (("attach_rate", 0, 20, None), ("detach_rate", 0, 20, None),
                                              ("capture_distance", 0.1, 10, 1.5), ("spring_k", 0, 50, 2.0),
                                              ("rest_length", 0, 5, 0.5)):
                number(t.get(field, default), path + "." + field, low, high)
            reference(t.get("required_mark"), mark_ids, path + ".required_mark", True)
            for field in ("occupancy_attach_multiplier", "occupancy_detach_multiplier"):
                if field in t:
                    factors = obj(t[field], path + "." + field)
                    for key, value in factors.items():
                        if key not in ("occupied", "vacant"):
                            errors.append(path + "." + field + " has an unknown occupancy state.")
                        number(value, path + "." + field + "." + str(key), 0, 1000)
    regions = arr(config.get("regulatory_regions", []), "regulatory_regions", MAX_REGULATORY_REGIONS)
    identity(regions, "regulatory_regions")
    gene_lookup = {g.get("id"): g for g in genes if isinstance(g, dict) and isinstance(g.get("id"), str)}
    promoters = set()
    for k, r in enumerate(regions):
        path = f"regulatory_regions[{k}]"
        r = obj(r, path)
        region(r, path)
        if r.get("kind") not in ("enhancer", "promoter"):
            errors.append(path + ".kind must be enhancer or promoter.")
        reference(r.get("target_gene"), gene_ids, path + ".target_gene")
        for field in ("tf_species", "coactivator_species"):
            reference(r.get(field), species_ids, path + "." + field, True)
        for field in ("tf_affinity_multiplier", "activation_gain", "initiation_gain", "coactivator_gain"):
            number(r.get(field), path + "." + field, 0, 20)
        number(r.get("contact_radius"), path + ".contact_radius", .2, 5)
        if r.get("tf_release_multiplier") is not None:   # optional; absent = 1
            number(r["tf_release_multiplier"], path + ".tf_release_multiplier", 0.001, 100)
        # Optional response to contact; absent = "linear" (the region acts while it touches the promoter).
        response = r.get("contact_response", "linear")
        if response not in ("linear", "steps"):
            errors.append(path + ".contact_response must be linear or steps.")
        elif response == "steps":
            if r.get("kind") != "enhancer":
                errors.append(path + ".contact_response steps applies to enhancer regions only.")
            number(r.get("regulatory_steps"), path + ".regulatory_steps", 1, 20, integer=True)
            number(r.get("step_forward_rate"), path + ".step_forward_rate", 0, 1000)
            number(r.get("step_backward_rate"), path + ".step_backward_rate", 0, 1000)
        if not isinstance(r.get("enabled"), bool):
            errors.append(path + ".enabled must be boolean.")
        target = r.get("target_gene")
        if r.get("kind") == "promoter" and r.get("enabled") and isinstance(target, str):
            if target in promoters:
                errors.append(path + ": only one enabled promoter region is allowed per target gene.")
            promoters.add(target)
            promoter_start = gene_lookup.get(target, {}).get("start")
            values = (r.get("start"), r.get("end"), promoter_start)
            if all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in values):
                if not values[0] <= values[2] <= values[1]:
                    errors.append(path + ": promoter region must contain the target gene start bead.")
        if r.get("enabled") and r.get("coactivator_species") and r.get("tf_species"):
            pair = tuple(sorted([str(r["tf_species"]), str(r["coactivator_species"])]))
            if pair not in pair_keys:
                warnings.append(path + ": recruitment requires a TF–coactivator protein interaction rule, which is currently absent.")
    if not errors:
        from .stability import stability_warnings
        warnings += stability_warnings(config)
    return {"valid": not errors, "errors": errors, "warnings": warnings,
            "particle_count": int(particle_count), "genomic_span_bp": genomic_span}


def checked_config(config):
    report = validate_config(config)
    if not report["valid"]:
        raise ConfigError(report["errors"])
    return copy.deepcopy(config)
