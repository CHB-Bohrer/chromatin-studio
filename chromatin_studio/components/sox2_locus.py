"""The Sox2 locus in mouse ES cells at 1 kb: model against Micro-C and live imaging.

Model: ``loci.sox2_locus_config`` (mm10 chr3:33.65-35.65 Mb, 2,000 beads, the
Sox2 start at bead 1000). Polymer and extrusion are the Jusuf 2026 baseline;
CTCF sites and their directions come from ChIP-seq peaks and motif strand
(``references/sox2/locus.json``). Nothing in the model is fitted to the data
it is compared with here, so every experimental check is a prediction.

Compared with:

1. Micro-C (Hsieh et al. 2020): the decay of contact frequency with genomic
   separation, the distance-normalized map, insulation, and the enrichment of
   the Sox2 promoter - SCR contact. Micro-C gives relative frequencies, so
   only shapes and ratios are compared, never absolute probabilities.
2. Live imaging of labelled pairs (Alexander et al. 2019, per-frame tracks in
   ``references/sox2/alexander2019_tracking.json``; Platania et al. 2024), in
   nanometres and seconds through the 1 kb clock (``core.KB1_CLOCK``, needs
   review). Alexander's labels sit about 250 nm apart even when only 14 kb of
   DNA separates them (their line with 1-112 kb deleted), so their distances
   are compared as mean squares above that line: what the genomic separation
   adds. The same subtraction gives the two-point relaxation in time.

Cases: ``extrusion`` (cohesin and CTCF) and ``bare`` (neither). A third case,
``extrusion_ep`` (plus a 3 kT well between the promoter and the SCR elements),
is defined but in no scale: it costs about eight times more per step. Add it
with ``--set cases=...`` when wanted.

Limits that bear on the reading: one 2 Mb chain in its own sphere is confined
beyond about 100 kb (docs/JUSUF2026.md); the contact radius of Micro-C is not
known, so three radii are reported; ``pilot`` and ``standard`` run extrusion 16
and 4 times faster than the clock allows (processivity unchanged) at dt 0.01.

Which runs count. Every report carries the label of the project's shared
research-grade standard (``chromatin_studio.sampling.grade``, gathered for
this study in ``sox2_grade.py``): ``research_grade``, ``preliminary`` or
``smoke``. It asks for a measured relaxation time of the separation vector at
the largest separation compared, a burn-in of 5 and a production of 10 of
them per replica, 8 replicas, no drift, two kinds of starting state, a
companion at half the time step, a system-size test and checks precise enough
to fail. This study adds extrusion at its physical speed, the baseline time
step and a bare chain within 10% of the 70,000-bead chain. Only the
``production`` scale is built to meet all of it; the other scales are trials
and say so in their first finding.

Engines: ``engine`` selects the reference engine (``numpy``), the compiled
engine or the OpenMM coupled engine (docs/FAST_ENGINES.md; statistically
equivalent, not trajectory-identical). With ``checkpoint_dir`` a replica
writes an exact checkpoint and its running sums every ``checkpoint_minutes``
and continues from them, also into a longer run.
"""

import csv
import hashlib
import json
import math
import os
import socket
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from ..engine import Simulation
from ..loci import REFERENCES, bead_of, sox2_annotation, sox2_locus_config, sphere_radius
from .run_sizing import replica_index, set_positions
from .sox2_grade import grade_report
from .core import (EXPERIMENTAL, KB1_CLOCK, NUMERICAL, band, check, figure, mean_sem, series, source,
                   validated)

REFERENCE = REFERENCES / "sox2"
HIST_WIDTH, HIST_BINS = 0.25, 320            # distance histograms: 0.25 bead units up to 80
R2_SEPARATIONS = [1, 2, 5, 10, 20, 50, 100, 125, 200, 500]
MSD_LAGS = [1, 2, 3, 5, 8, 12, 20, 30, 50, 80, 120, 200, 300, 500, 800, 1200, 2000, 3000, 5000]   # in samples
# Alexander 2019 cell line that each model pair is compared with.
HELD_HALF_WIDTH = 125                 # beads to each side of the held bead that count as the held region
HELD_PAIR = "alexander_sox2_scr"      # a hold (``hold_locus``) acts on the bead midway between this pair
ALEXANDER_LINES = {"alexander_sox2_scr": "Sox2-SCR_ESC", "alexander_control": "Control-Control_ESC",
                   "alexander_scr_control": "SCR-Control_ESC"}
PAIRS = {                                     # imaging label pairs (keys of locus.json imaging_labels)
    "alexander_sox2_scr": ("alexander2019_sox2", "alexander2019_scr"),
    "alexander_control": ("alexander2019_control_a", "alexander2019_control_b"),
    "alexander_scr_control": ("alexander2019_scr", "alexander2019_scr_control_b"),
    "alexander_short": ("alexander2019_sox2", "alexander2019_sox2_plus_14kb"),
    "platania_sox2_scr": ("platania2024_promoter", "platania2024_scr"),
}
# Scalars recorded at every sample; their block means go into the run file for the convergence analysis.
SERIES_NAMES = ([f"r2_{s}" for s in R2_SEPARATIONS] + [f"d2_{name}" for name in PAIRS]
                + ["contacts_short", "contacts_long", "sox2_scr_contacts", "rg2", "mean_loop"])
SERIES_INDEX = {name: k for k, name in enumerate(SERIES_NAMES)}
SERIES_ROWS = 4000
VECTOR_ROWS = 2000

STUDY = {
    "id": "sox2_locus",
    "title": "Sox2 locus in mouse ES cells at 1 kb: contacts and distances",
    "components": ["chromatin mechanics", "cohesin extrusion", "CTCF capture from ChIP-seq peaks",
                   "optional enhancer-promoter attraction"],
    "question": "Without fitting anything to this locus, how close does the 1 kb baseline come to the measured "
                "contact map and to the measured Sox2 - enhancer distance?",
    "evidence": [EXPERIMENTAL, NUMERICAL],
    "sources": [
        source("Hsieh et al. (2020) Mol. Cell 78:539", "https://doi.org/10.1016/j.molcel.2020.03.002",
               "Micro-C contact map of mouse ES cells (4DN file 4DNFINNZDDXV, 1 kb bins, mm10)."),
        source("Alexander et al. (2019) eLife 8:e41769", "https://doi.org/10.7554/eLife.41769",
               "Per-frame 3D positions of label pairs (20 s frames): Sox2-SCR, two control pairs, and a line "
               "with 1-112 kb deleted. Mean 3D distance 339 nm for Sox2-SCR and 253 nm with the deletion."),
        source("Platania et al. (2024) Sci. Adv. 10:eadq0987", "https://doi.org/10.1126/sciadv.adq0987",
               "Median 2D distance of 164 nm (live) and 160 nm (fixed) between labels at the Sox2 promoter "
               "and inside the SCR."),
        source("ENCODE Project, experiments ENCSR362VNF and ENCSR000CCB", "https://www.encodeproject.org/",
               "CTCF ChIP-seq peaks in mouse ES cells (positions and signal of the model's barriers).",
               used_as="model input"),
        source("Jusuf et al. (2026) Nat. Struct. Mol. Biol.", "https://doi.org/10.1038/s41594-026-01819-2",
               "Polymer and extrusion parameters of the baseline; 550 bp/s per motor subunit.",
               used_as="model input"),
    ],
    "scales": {
        "smoke": {"scale_name": "smoke", "dt": 0.01, "run_units": 40.0, "burn_in_fraction": 0.25, "sample_units": 4.0,
                  "time_compression": 400.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                  "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 200,
                  "cases": ["extrusion", "bare"], "replicas": 1, "seed": 3405, "engine": "numpy", "reaction_interval": 1,
                  "burn_in_units": None, "checkpoint_dir": None, "checkpoint_minutes": 20, "platform": None,
                  "device_index": None, "long_range_kb": 500, "surroundings_particles": None, "surroundings_chain_beads": None, "r2_shells": None, "hold_locus": None, "compact_from_replica": None,
                  "companion_replicas": None, "start_order": None},
        # Exploratory: fits a cloud session. Extrusion and unloading run 16 times
        # faster than the 1 kb clock allows (processivity unchanged) and dt is
        # 0.01, the engine's upper limit, instead of the baseline's 0.004.
        "pilot": {"scale_name": "pilot", "dt": 0.01, "run_units": 10000.0, "burn_in_fraction": 0.25, "sample_units": 4.0,
                  "time_compression": 16.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                  "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 250,
                  "cases": ["extrusion", "bare"], "replicas": 4, "seed": 3405, "engine": "numpy", "reaction_interval": 1,
                  "burn_in_units": None, "checkpoint_dir": None, "checkpoint_minutes": 20, "platform": None,
                  "device_index": None, "long_range_kb": 500, "surroundings_particles": None, "surroundings_chain_beads": None, "r2_shells": None, "hold_locus": None, "compact_from_replica": None,
                  "companion_replicas": None, "start_order": None},
        # Contact map and distances. Extrusion and unloading run 4 times faster than
        # the clock allows, so a replica spans three cohesin residences while a
        # 150 kb loop still relaxes about twice per residence. Bare-chain dynamics
        # are unaffected by the compression and give the relaxation check.
        "standard": {"scale_name": "standard", "dt": 0.01, "run_units": 60000.0, "burn_in_fraction": 0.1, "sample_units": 10.0,
                     "time_compression": 4.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                     "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 250,
                     "cases": ["extrusion", "bare"], "replicas": 8, "seed": 3405, "engine": "numpy", "reaction_interval": 1,
                  "burn_in_units": None, "checkpoint_dir": None, "checkpoint_minutes": 20, "platform": None,
                  "device_index": None, "long_range_kb": 500, "surroundings_particles": None, "surroundings_chain_beads": None, "r2_shells": None, "hold_locus": None, "compact_from_replica": None,
                  "companion_replicas": None, "start_order": None},
        # Physical ratio of extrusion to polymer motion (550 bp/s per leg, 273 s
        # residence at 3.40 ms per unit) at the baseline time step: relaxation
        # with extrusion. One replica is 340 s, about 1.2 residences, so its
        # contact map is noisy; use ``standard`` for the map.
        "dynamics": {"scale_name": "dynamics", "dt": 0.004, "run_units": 100000.0, "burn_in_fraction": 0.1, "sample_units": 20.0,
                     "time_compression": 1.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                     "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 0, "partial_every": 250,
                     "cases": ["extrusion", "bare"], "replicas": 6, "seed": 3405, "engine": "numpy", "reaction_interval": 1,
                  "burn_in_units": None, "checkpoint_dir": None, "checkpoint_minutes": 20, "platform": None,
                  "device_index": None, "long_range_kb": 500, "surroundings_particles": None, "surroundings_chain_beads": None, "r2_shells": None, "hold_locus": None, "compact_from_replica": None,
                  "companion_replicas": None, "start_order": None},
        # The scale meant for results. Extrusion at its physical speed, the baseline
        # time step, the compiled engine, and the locus (with 250 kb of plain chain
        # on either side) among inert filler beads in a sphere sized for pairs
        # 125 kb apart (``chromatin_studio.surroundings``), which is also the
        # largest separation compared with data here. 500,000 units are 1,700 s
        # per replica, 680 s of them burn-in; whether that is long enough is not
        # assumed but measured: the report stays PRELIMINARY until the shared
        # research-grade standard is met. Replicas 0-3 start from the engine's
        # own start, 4-7 from a compressed one; the companion case
        # ``extrusion_half_dt`` (add it with ``--set cases=...``) runs
        # ``companion_replicas`` replicas. Give ``checkpoint_dir``: an interrupted replica
        # then continues exactly, and a later run with a larger ``run_units`` and
        # the same ``checkpoint_dir`` extends the replicas instead of restarting.
        "production": {"scale_name": "production", "dt": 0.004, "run_units": 500000.0, "burn_in_fraction": 0.1, "sample_units": 12.8,
                       "time_compression": 1.0, "cutoffs": [1.5, 2.0, 3.0], "map_cutoff": 3.0, "map_bin": 5,
                       "ctcf_max_capture": 0.95, "ctcf_half_signal": 1.0, "flank_kb": 250, "partial_every": 500,
                       "cases": ["extrusion", "bare", "extrusion_half_dt"], "replicas": 8, "seed": 3405,
                       "engine": "compiled",
                       "reaction_interval": 64, "burn_in_units": 200000.0, "checkpoint_dir": None,
                       "checkpoint_minutes": 20, "platform": None, "device_index": None, "long_range_kb": 125,
                       "surroundings_particles": 13000, "surroundings_chain_beads": None, "r2_shells": None, "hold_locus": None,
                       "compact_from_replica": 4, "companion_replicas": 4,
                       # Which jobs start first when there are more jobs than workers (``job_order``).
                       # The bare chain goes first: nothing in it depends on the 1 kb clock, which sets
                       # the cohesin speed in simulation units and is still preliminary.
                       "start_order": ["bare:begun", "bare:fresh", "extrusion_half_dt", "extrusion:fresh",
                                       "extrusion:begun"]},
    },
}

CASES = {"extrusion": {"extrusion": True, "ep": False}, "bare": {"extrusion": False, "ep": False},
         "extrusion_ep": {"extrusion": True, "ep": True},
         # Companion for the standard's time-step criterion: half the time step, and with the same number of
         # steps per reaction step half the reaction interval in time. Twice the cost per replica.
         "extrusion_half_dt": {"extrusion": True, "ep": False, "dt_factor": 0.5}}


def cases(params):
    return [{"id": name, **CASES[name]} for name in params["cases"]]


def build_config(params, case, seed):
    config = sox2_locus_config(extrusion=case["extrusion"], ep_attraction=case["ep"],
                               seconds_per_unit=KB1_CLOCK["time_s_per_unit"],
                               time_compression=params["time_compression"],
                               max_capture=params["ctcf_max_capture"], half_signal=params["ctcf_half_signal"],
                               flank_kb=params.get("flank_kb", 0))
    if params.get("surroundings_particles"):
        # The one shared way to give a region surroundings: inert filler in a larger sphere, as free
        # beads or, with ``surroundings_chain_beads``, joined into inert chains of that many beads.
        from ..surroundings import with_surroundings
        config = with_surroundings(config, particles=int(params["surroundings_particles"]),
                                   chain_beads=int(params.get("surroundings_chain_beads") or 1))
    config["simulation"]["dt"] = params["dt"] * case.get("dt_factor", 1.0)
    if params.get("hold_locus"):
        # Optional hold (``{"radius": r, "stiffness": k}``; unset in every scale): the bead midway between the
        # Sox2 and SCR labels feels no force within ``r`` of the sphere's centre and a spring back beyond it, so
        # that this region stays in the part of the sphere that is free of the wall.
        hold = params["hold_locus"]
        config["simulation"]["holds"] = [{"bead": held_bead(params), "center": [0.0, 0.0, 0.0],
                                          "radius": float(hold["radius"]), "stiffness": float(hold["stiffness"])}]
    config["seed"] = int(seed)
    return validated(config)


def held_bead(params):
    """Chain index of the bead a hold acts on: midway between the Sox2 and SCR labels (flank included)."""
    a, b = _label_beads(sox2_annotation())[HELD_PAIR]
    return int(params.get("flank_kb", 0)) + (a + b) // 2


def _label_beads(annotation):
    labels = annotation["imaging_labels"]
    return {name: (bead_of(annotation, labels[a]), bead_of(annotation, labels[b]))
            for name, (a, b) in PAIRS.items() if a in labels and b in labels}


def _engine(params, config, extrusion):
    """A new run on the requested engine, with the extruders in their 1D steady state.

    ``numpy`` is the reference engine. ``compiled`` and ``openmm`` move the
    particles in their own kernels and run the unchanged reaction step every
    ``reaction_interval`` steps (docs/FAST_ENGINES.md): statistically
    equivalent to the reference engine, not trajectory-identical.
    """
    name = params.get("engine", "numpy")
    interval = int(params.get("reaction_interval") or 1)
    if name == "numpy":
        run = Simulation(config)
    elif name == "compiled":
        from ..compiled import CompiledSimulation
        run = CompiledSimulation(config, reaction_interval=interval)
    elif name == "openmm":
        if extrusion:
            raise ValueError("The OpenMM engine cannot start from the pre-grown loops of this study (its links have "
                             "a cutoff); run the extrusion cases on the compiled engine.")
        from ..openmm_coupled import CoupledSimulation
        run = CoupledSimulation(config, platform=params.get("platform") or "CUDA",
                                device_index=params.get("device_index"), reaction_interval=interval)
    else:
        raise ValueError(f"Unknown engine '{name}'. Use numpy, compiled or openmm.")
    if extrusion:
        # 1D steady state of the extruders before mechanics (positions do not enter).
        inner = getattr(run, "_sim", run)
        rate, off = inner.cohesin_config["step_rate"], inner.cohesin_config["off_rate"]
        for _ in range(int(3.0 / off / (0.5 / rate))):
            inner._advance_cohesin(0.5 / rate)
        if inner is not run:
            run.resync()       # the fast engine takes over the moved extruders
    return run


def _signature(params, case, seed, every, burn, start="walk"):
    """Everything a continued run must share with the run that wrote the checkpoint."""
    keys = sorted(set(params) - {"run_units", "burn_in_fraction", "burn_in_units", "partial_every", "replicas",
                                 "cases", "checkpoint_dir", "checkpoint_minutes", "seed",
                                 # added after the first production replicas had started; a plain-start
                                 # replica keeps the signature it had then
                                 "scale_name", "compact_from_replica", "companion_replicas", "start_order"})
    if not params.get("surroundings_chain_beads"):
        keys = [k for k in keys if k != "surroundings_chain_beads"]   # free filler beads: the signature it always had
    if not params.get("r2_shells"):
        keys = [k for k in keys if k != "r2_shells"]                  # no record by position: the signature it always had
    if not params.get("hold_locus"):
        keys = [k for k in keys if k != "hold_locus"]                 # no hold: the signature it always had
    record = {"params": {k: params[k] for k in keys}, "case": case["id"], "seed": int(seed),
              "every": int(every), "burn": int(burn), "series": SERIES_NAMES}
    if start != "walk":
        record["start"] = start
    return json.dumps(record, sort_keys=True)


def _shorter_burn_in(stored, wanted, step):
    """The stored burn-in (in steps) when a checkpoint differs from the wanted run only by a shorter burn-in
    that the wanted one can still replace: the replica has not passed the new burn-in yet. Otherwise None.

    Sampling reads the model and draws no random numbers, so the engine state at a step does not depend on
    where the burn-in ended; continuing with a longer burn-in gives the run that a start with it would give.
    """
    try:
        old, new = json.loads(stored), json.loads(wanted)
    except ValueError:
        return None
    if {k: v for k, v in old.items() if k != "burn"} != {k: v for k, v in new.items() if k != "burn"}:
        return None
    if not int(old["burn"]) < int(new["burn"]) or int(step) > int(new["burn"]):
        return None
    return int(old["burn"])


def _filler_form(record):
    """How a report words the filler of a run: free beads swell the chain, chains of beads screen it."""
    size = int(record.get("filler_chain_beads", 1) or 1)
    return f" joined into chains of {size}" if size > 1 else " (free beads, which swell the chain)"


def _stem(case, seed):
    return f"sox2_locus-{case['id']}-seed{int(seed)}"


def job_order(params, case, replica, seed):
    """Which jobs the runner starts first (smaller first). Seeds and results do not depend on it.

    ``start_order`` lists groups of jobs in the order they should start: a case
    id, or a case id with ``:begun`` (the replica has a checkpoint) or ``:fresh``
    (it has none). Jobs in no listed group start last. Within a group, and without
    ``start_order``, the longest go first: a half-time-step companion takes twice
    the steps of any other replica, and a replica with a checkpoint has part of
    its run behind it. Among equals the two kinds of start alternate. With more jobs than workers the order decides how long the
    whole set takes: for the full ``production`` set on six workers plan order
    leaves two workers idle at the end and takes about a quarter longer. Only
    whether the checkpoint file exists is looked at; nothing is opened.
    """
    companion = case.get("dt_factor", 1.0) < 1.0
    folder = params.get("checkpoint_dir")
    begun = bool(folder) and (Path(folder) / (_stem(case, seed) + ".cschk")).exists()
    groups = list(params.get("start_order") or [])
    for entry in groups:
        name, _, state = str(entry).partition(":")
        if name not in CASES or state not in ("", "begun", "fresh"):
            raise ValueError(f"start_order: '{entry}' is not a case id, optionally followed by ':begun' or ':fresh'.")
    mine = (case["id"], f"{case['id']}:{'begun' if begun else 'fresh'}")
    group = next((index for index, entry in enumerate(groups) if entry in mine), len(groups))
    # Then the two kinds of start in turn (replica 0, the first compact one, replica 1, the next compact
    # one, ...): whatever part of a case has run so far then holds both kinds, which the comparison between
    # starts and any early reading need.
    compact = params.get("compact_from_replica")
    turn = replica if compact is None else 2 * replica if replica < compact else 2 * (replica - compact) + 1
    listed = list(params.get("cases") or [])
    place = listed.index(case["id"]) if case["id"] in listed else len(listed)       # cases stay in plan order
    return (group, 0 if companion else 1, 1 if begun else 0, place, turn)


class _Store:
    """Engine checkpoint plus the running sums of one replica, written so that a pair always matches.

    Order of a save: sums under a temporary name, then the engine checkpoint
    (``chromatin_studio.checkpoint``, exact), then the sums under their final
    name. Whichever of the two sum files carries the checkpoint's step count is
    the one that belongs to it, wherever a save was interrupted.
    """

    def __init__(self, folder, case, seed):
        self.folder = Path(folder)
        self.folder.mkdir(parents=True, exist_ok=True)
        stem = _stem(case, seed)
        self.engine, self.sums, self.next = (self.folder / f"{stem}{end}" for end in (".cschk", ".sums.npz", ".sums.next.npz"))

    def save(self, engine, arrays):
        from .. import checkpoint
        scratch = self.next.with_name(self.next.name + ".tmp.npz")
        np.savez(scratch, **arrays)
        os.replace(scratch, self.next)
        checkpoint.save(engine, self.engine, note="sox2_locus component study")
        os.replace(self.next, self.sums)
        claim = self.engine.with_suffix(".lock")
        if claim.exists():
            os.utime(claim)            # renew the claim on this replica (``claim_replica``)

    def load(self, signature, params):
        from .. import checkpoint
        if not self.engine.exists():
            return None
        step = int(checkpoint.read_header(self.engine)["step"])
        for path in (self.next, self.sums):
            if not path.exists():
                continue
            with np.load(path, allow_pickle=False) as data:
                arrays = {key: data[key] for key in data.files}
            if int(arrays["step"]) != step:
                continue
            if str(arrays["signature"]) != signature:
                earlier = _shorter_burn_in(str(arrays["signature"]), signature, step)
                if earlier is None:
                    raise ValueError(f"{self.engine} was written with other settings; use a new checkpoint_dir. "
                                     f"(Only a longer burn-in may change, and only to a time the replica has not "
                                     f"passed: it is at step {step}.)")
                # Same trajectory, longer burn-in: the samples taken so far become burn-in. They are set aside
                # under their own name, never deleted, and the caller starts its sums again.
                kept = self.sums.with_name(self.sums.name.replace(".sums.npz", f".sums.burn{earlier}.npz"))
                if not kept.exists():
                    scratch = kept.with_name(kept.name + ".tmp.npz")
                    np.savez(scratch, **arrays)
                    os.replace(scratch, kept)
                arrays = dict(arrays, longer_burn_in_from=np.int64(earlier))
            options = {"device_index": params["device_index"]} if params.get("engine") == "openmm" else {}
            return checkpoint.load(self.engine, **options), arrays
        raise ValueError(f"{self.engine} has no matching sums file; move it away to start this replica afresh.")


# A claim that has not been renewed for this many checkpoint intervals counts as abandoned.
LOCK_GRACE = 3.0


def _process_alive(pid):
    """Whether a process with this id exists on this machine. When that cannot be told: True."""
    try:
        pid = int(pid)
        if sys.platform == "win32":
            # os.kill(pid, 0) would terminate the process on Windows; ask for its exit code instead.
            import ctypes
            kernel = ctypes.WinDLL("kernel32", use_last_error=True)
            handle = kernel.OpenProcess(0x1000, False, pid)          # PROCESS_QUERY_LIMITED_INFORMATION
            if not handle:
                return ctypes.get_last_error() == 5                  # access denied: it exists
            try:
                code = ctypes.c_ulong()
                return bool(kernel.GetExitCodeProcess(handle, ctypes.byref(code))) and code.value == 259   # STILL_ACTIVE
            finally:
                kernel.CloseHandle(handle)
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except Exception:                  # no permission, an odd platform, a damaged claim: assume it runs
        return True


def _process_started(pid):
    """When the process with this id started, as a number that differs between two processes; None if unknown.

    A process id alone does not identify a process: after a crash and restart of the machine the id in a
    leftover claim can belong to an unrelated program. Id and start time together do.
    """
    try:
        pid = int(pid)
        if sys.platform == "win32":
            import ctypes
            from ctypes import wintypes
            kernel = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel.OpenProcess.restype = wintypes.HANDLE
            kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
            kernel.GetProcessTimes.argtypes = (wintypes.HANDLE,) + (ctypes.POINTER(wintypes.FILETIME),) * 4
            kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
            handle = kernel.OpenProcess(0x1000, False, pid)          # PROCESS_QUERY_LIMITED_INFORMATION
            if not handle:
                return None
            try:
                created, ended, in_kernel, in_user = (wintypes.FILETIME() for _ in range(4))
                if not kernel.GetProcessTimes(handle, ctypes.byref(created), ctypes.byref(ended),
                                              ctypes.byref(in_kernel), ctypes.byref(in_user)):
                    return None
                return (created.dwHighDateTime << 32) | created.dwLowDateTime
            finally:
                kernel.CloseHandle(handle)
        text = Path(f"/proc/{pid}/stat").read_text()
        return int(text.rsplit(")", 1)[1].split()[19])               # field 22: start time in clock ticks since boot
    except Exception:
        return None


def _claim_holder_lives(claim):
    """Whether the process that wrote ``claim`` still exists here: its id exists and, where both are known,
    it started when the claim says. Unknown counts as alive (the time since the last renewal then decides)."""
    if not _process_alive(claim.get("pid")):
        return False
    then, now = claim.get("started"), _process_started(claim.get("pid"))
    return then is None or now is None or then == now


def claim_replica(folder, stem, checkpoint_minutes=20.0):
    """Mark one replica of ``folder`` as being run by this process; refuse if a live process holds it.

    Two processes on one replica would overwrite each other's checkpoint and sums, silently. That happens
    more easily than it sounds: stopping the runner does not stop its worker processes, which run on as
    orphans, and the same command started again would run the same replicas beside them. The claim is a
    small file ``<stem>.lock`` (process id, machine, time) that every checkpoint save renews. A claim
    counts as held while its process exists on this machine and it was renewed within ``LOCK_GRACE``
    checkpoint intervals; an abandoned one (a killed job, a restart of the machine) is replaced.
    The process is identified by its id and its start time, so an id that another program received
    after a restart of the machine does not keep a claim alive.
    Returns the path to hand to ``release_replica``.
    """
    path = Path(folder) / f"{stem}.lock"
    path.parent.mkdir(parents=True, exist_ok=True)
    mine = {"pid": os.getpid(), "started": _process_started(os.getpid()), "host": socket.gethostname(),
            "claimed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    limit = LOCK_GRACE * 60.0 * float(checkpoint_minutes or 20.0) + 120.0
    for _attempt in range(3):
        try:
            handle = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                other, age = json.loads(path.read_text(encoding="utf-8")), time.time() - path.stat().st_mtime
            except (OSError, ValueError):
                time.sleep(0.5)        # being written or removed at this moment
                continue
            held = age < limit and (other.get("host") != mine["host"] or _claim_holder_lives(other))
            if held and other.get("pid") != mine["pid"]:
                raise RuntimeError(
                    f"{path.name}: this replica is being run by process {other.get('pid')} on {other.get('host')} "
                    f"(claimed {other.get('claimed_utc')}, renewed {age / 60:.0f} minutes ago). Two processes on one "
                    f"replica destroy its checkpoint. Stop that process first (the runner's worker processes "
                    f"outlive the runner), or wait {limit / 60:.0f} minutes after its last save.")
            try:
                os.remove(path)
            except OSError:
                pass
            continue
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            json.dump(mine, stream)
        return path
    raise RuntimeError(f"{path.name}: could not claim the replica (the claim file keeps changing).")


def release_replica(path):
    """Give a claim back, if it is still this process's."""
    try:
        if path is not None and json.loads(Path(path).read_text(encoding="utf-8")).get("pid") == os.getpid():
            os.remove(path)
    except (OSError, ValueError):
        pass


def shell_edges(shells):
    """Outer radius of each of ``shells`` shells of equal volume, in units of the sphere radius."""
    return np.array([((k + 1) / shells) ** (1.0 / 3.0) for k in range(shells)])


def shell_sums(x, separations, radius, shells, cutoff):
    """Distances along a chain by where in the sphere the pair sits.

    For every separation and every shell of equal volume between the centre of the sphere and its wall:
    the sum of squared distances, the number of pairs closer than ``cutoff`` and the number of pairs, over
    all pairs of beads that far apart along ``x`` whose middle bead (the bead ``separation // 2`` after the
    first) lies in that shell. The last shell also takes beads outside the nominal radius (the wall is
    soft). A wall folds a chain back, so pairs near it are closer than in a large volume; the inner shells
    hold the value without a wall (docs/SOX2_LOCUS.md, "The wall of every sphere"). Reads positions only.
    """
    x = np.asarray(x, dtype=float)
    which = np.minimum(np.searchsorted(shell_edges(shells), np.sqrt(np.sum(x * x, axis=1)) / float(radius), side="left"),
                       shells - 1)
    out = np.zeros((len(separations), shells, 3))
    for k, s in enumerate(separations):
        if s >= len(x):
            continue
        d = x[s:] - x[:-s]
        sq = np.sum(d * d, axis=1)
        shell = which[s // 2:s // 2 + len(sq)]
        out[k, :, 0] = np.bincount(shell, weights=sq, minlength=shells)
        out[k, :, 1] = np.bincount(shell, weights=(sq < cutoff * cutoff).astype(float), minlength=shells)
        out[k, :, 2] = np.bincount(shell, minlength=shells)
    return out


def simulate(params, case, seed, save_partial):
    """One replica. With a checkpoint folder the replica is claimed first, so that it cannot run twice at once."""
    claim = (claim_replica(params["checkpoint_dir"], _stem(case, seed), params.get("checkpoint_minutes"))
             if params.get("checkpoint_dir") else None)
    try:
        return _simulate(params, case, seed, save_partial)
    finally:
        release_replica(claim)


def _simulate(params, case, seed, save_partial):
    annotation = sox2_annotation()
    config = build_config(params, case, seed)
    cutoffs = [float(c) for c in params["cutoffs"]]
    map_index = cutoffs.index(float(params["map_cutoff"]))
    block = int(params["map_bin"])
    labels = _label_beads(annotation)
    promoter = bead_of(annotation, next(e for e in annotation["elements"] if e["id"] == "Sox2")["start"])
    scr = next(e for e in annotation["elements"] if e["id"] == "SCR")
    scr_beads = np.arange(bead_of(annotation, scr["start"]), bead_of(annotation, scr["end"] - 1) + 1)
    dt = float(config["simulation"]["dt"])
    every = max(1, int(round(params["sample_units"] / dt)))
    interval = int(params.get("reaction_interval") or 1)
    if params.get("engine", "numpy") != "numpy" and every % interval:
        raise ValueError("sample_units / dt must be a multiple of reaction_interval.")
    total = int(params["run_units"] / dt)
    if params.get("burn_in_units") is not None:
        burn = (int(params["burn_in_units"] / dt) // every) * every
    else:
        burn = (int(total * params["burn_in_fraction"]) // every) * every
    replica = replica_index(params, seed)
    if case.get("dt_factor", 1.0) != 1.0 and params.get("companion_replicas") is not None \
            and replica >= int(params["companion_replicas"]):
        # A companion case needs fewer replicas than the main case; the runner asks for all of them.
        return {"samples": 0, "skipped": "companion case: only companion_replicas replicas are run"}
    first_compact = params.get("compact_from_replica")
    start = "compact" if first_compact is not None and replica >= int(first_compact) else "walk"
    signature = _signature(params, case, seed, every, burn, start)
    store = _Store(params["checkpoint_dir"], case, seed) if params.get("checkpoint_dir") else None
    restored = store.load(signature, params) if store else None
    if restored:
        sim, saved = restored
    else:
        sim, saved = _engine(params, config, case["extrusion"]), None
        if start == "compact":
            # A second kind of start (research-grade standard): every particle moved toward the centre. The
            # bounded soft core and the bonds push the model back out; agreement of these replicas with the
            # plain ones is an equilibration test.
            set_positions(sim, 0.6 * np.asarray(sim.positions, dtype=float))
    # With flanks the chain is longer than the annotated window; everything below is measured on the window.
    flank = int(params.get("flank_kb", 0))
    n = sim.n_chromatin - 2 * flank
    nb = n // block
    names = list(labels)
    ps = np.zeros((len(cutoffs), n), dtype=np.int64)
    coarse = np.zeros(nb * nb, dtype=np.int64)
    view = np.zeros((len(cutoffs), n), dtype=np.int64)
    r2 = np.zeros(len(R2_SEPARATIONS))
    # Optional record by position in the sphere (``r2_shells`` shells of equal volume): one block of sums per
    # ``partial_every`` samples, so that a reader can take errors over time blocks.
    shells = int(params.get("r2_shells") or 0)
    sphere = float(config["simulation"]["confinement_radius"])
    # With a hold (``hold_locus``, stiffness 0 included) the same sums are also kept for the pairs inside the
    # held region alone (``HELD_HALF_WIDTH`` beads to each side of the held bead): rows after the first
    # ``len(R2_SEPARATIONS)``. A hold of stiffness 0 records the same region of a chain that is not held.
    held = held_bead(params) - flank if shells and params.get("hold_locus") else None
    rows = len(R2_SEPARATIONS) * (2 if held is not None else 1)
    shell_blocks = np.zeros((0, rows, max(shells, 1), 3))
    shell_now = np.zeros((rows, max(shells, 1), 3))
    label_blocks = np.zeros((0, len(names), max(shells, 1), 2))     # the labelled pairs: squared distance and samples
    label_now = np.zeros((len(names), max(shells, 1), 2))
    hist3 = np.zeros((len(names), HIST_BINS), dtype=np.int64)
    hist2 = np.zeros((len(names), HIST_BINS), dtype=np.int64)
    capacity = max(1, (total - burn) // every)
    tracks = np.zeros((len(names), capacity, 3))          # separation vector of each pair at every sample
    rows = np.zeros((capacity, len(SERIES_NAMES)))        # one row of scalar observables per sample
    loop_sum, loop_count, samples, wall = 0.0, 0, 0, 0.0
    resumed = 0
    burn_history = []                                     # earlier, shorter burn-ins of this replica, in steps
    if saved is not None and "burn_history" in saved:
        burn_history = [int(value) for value in json.loads(str(saved["burn_history"]))]
    if saved is not None and "longer_burn_in_from" in saved:
        # Continued with a longer burn-in: keep the engine, the clock and the history, start the sums again.
        burn_history.append(int(saved["longer_burn_in_from"]))
        wall, resumed = float(saved["wall"]), int(saved["resumed"]) + 1
    elif saved is not None:
        samples = int(saved["samples"])
        if samples > capacity:
            raise ValueError("The checkpoint holds a longer run than run_units asks for.")
        ps, coarse, view, r2 = saved["ps"], saved["coarse"], saved["view"], saved["r2"]
        hist3, hist2 = saved["hist3"], saved["hist2"]
        if shells:
            shell_blocks, shell_now = saved["shell_blocks"], saved["shell_now"]
            label_blocks, label_now = saved["label_blocks"], saved["label_now"]
        tracks[:, :samples], rows[:samples] = saved["tracks"], saved["rows"]
        loop_sum, loop_count, wall = float(saved["loop_sum"]), int(saved["loop_count"]), float(saved["wall"])
        resumed = int(saved["resumed"]) + 1
    # Which versions of this file advanced the replica (the engine's own source is pinned by the checkpoint).
    this_version = hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    if saved is None:
        versions = [this_version]
    else:
        versions = json.loads(str(saved["versions"])) if "versions" in saved else ["not recorded (checkpoint of 2026-12-25)"]
        if this_version not in versions:
            versions.append(this_version)

    def two_point_msd():
        """Mean squared change of each pair's separation vector at lags of whole samples."""
        lags = [lag for lag in MSD_LAGS if lag < samples]
        record = {"lag_units": [lag * every * sim.dt for lag in lags], "pairs": {}}
        for k, name in enumerate(names):
            v = tracks[k, :samples]
            record["pairs"][name] = {
                "sum": [float(np.sum((v[lag:] - v[:-lag]) ** 2)) for lag in lags], "count": [samples - lag for lag in lags]}
        return record

    def scalar_series():
        """Block means of the per-sample scalars: at most SERIES_ROWS rows, for the convergence analysis."""
        size = max(1, -(-samples // SERIES_ROWS))
        count = samples // size
        values = rows[:count * size].reshape(count, size, len(SERIES_NAMES)).mean(axis=1) if count else rows[:0]
        return {"names": SERIES_NAMES, "block_units": size * every * sim.dt,
                "values": [[float(f"{v:.5g}") for v in row] for row in values]}

    def pair_vectors():
        """Separation vector of every label pair at up to VECTOR_ROWS evenly spaced samples, for the
        relaxation time by ``sampling.vector_relaxation``."""
        stride = max(1, -(-samples // VECTOR_ROWS))
        return {"interval_units": stride * every * sim.dt,
                "pairs": {name: np.round(tracks[k, :samples:stride], 3).tolist() for k, name in enumerate(names)}}

    def observables():
        return {"beads": n, "chain_beads": int(sim.n_chromatin), "dt": sim.dt, "cutoffs": cutoffs, "map_cutoff": cutoffs[map_index], "map_bin": block,
                "samples": samples, "steps_done": int(sim.step_count), "time_done": float(sim.time),
                "particles": int(len(sim.positions)), "confinement_radius": float(config["simulation"]["confinement_radius"]),
                "filler_chain_beads": int(params.get("surroundings_chain_beads") or 1),
                "burn_in_units": burn * sim.dt, "engine": params.get("engine", "numpy"),
                "reaction_interval": interval if params.get("engine", "numpy") != "numpy" else 1,
                "resumed_from_checkpoint": resumed, "start": start, "study_versions": versions,
                "burn_in_extended_from_units": [value * sim.dt for value in burn_history],
                "ps": ps.tolist(), "coarse_map": coarse.tolist(), "promoter": promoter, "view": view.tolist(),
                "r2_separations": R2_SEPARATIONS, "r2_sum": r2.tolist(), "labels": {k: list(v) for k, v in labels.items()},
                "hist_width": HIST_WIDTH, "hist3": {name: hist3[k].tolist() for k, name in enumerate(names)},
                "hist2": {name: hist2[k].tolist() for k, name in enumerate(names)},
                "mean_loop_kb": loop_sum / loop_count if loop_count else None,
                "cohesin": dict(sim.cohesin_config) if case["extrusion"] else None,
                "barriers": len(sim.barriers), "seconds_per_step": seconds_per_step, "msd": two_point_msd(),
                "series": scalar_series(), "vectors": pair_vectors(),
                **({"r2_shells": {"shells": shells, "sphere_radius": sphere, "contact_radius": cutoffs[0],
                                  "outer_radius_over_sphere_radius": shell_edges(shells).tolist(),
                                  "columns": ["sum of squared distances", "contacts", "pairs"],
                                  "blocks": np.concatenate([shell_blocks, shell_now[None]])[:, :len(R2_SEPARATIONS)].tolist(),
                                  **({"held_region": {"bead": held, "half_width": HELD_HALF_WIDTH,
                                                      "hold": dict(params["hold_locus"])},
                                      "held_blocks": np.concatenate([shell_blocks, shell_now[None]])[:, len(R2_SEPARATIONS):].tolist()}
                                     if held is not None else {}),
                                  "label_columns": ["sum of squared distances", "samples"],
                                  "label_blocks": {name: np.concatenate([label_blocks, label_now[None]])[:, k].tolist()
                                                   for k, name in enumerate(names)}}} if shells else {})}

    def write_checkpoint():
        store.save(sim, {"step": np.int64(sim.step_count), "signature": np.str_(signature), "samples": np.int64(samples),
                         "ps": ps, "coarse": coarse, "view": view, "r2": r2, "hist3": hist3, "hist2": hist2,
                         **({"shell_blocks": shell_blocks, "shell_now": shell_now, "label_blocks": label_blocks,
                             "label_now": label_now} if shells else {}),
                         "tracks": tracks[:, :samples], "rows": rows[:samples], "loop_sum": np.float64(loop_sum),
                         "loop_count": np.int64(loop_count), "wall": np.float64(wall + time.perf_counter() - clock),
                         "resumed": np.int64(resumed), "versions": np.str_(json.dumps(versions)),
                         "burn_history": np.str_(json.dumps(burn_history))})

    seconds_per_step = wall / sim.step_count if sim.step_count else None
    clock = time.perf_counter()
    last_save = clock
    pause = 60.0 * float(params.get("checkpoint_minutes") or 20.0)
    short, long_ = (5, 50), (50, int(params.get("long_range_kb", 500)))     # kb bands of the two contact-count series
    while sim.step_count + every <= total:
        sim.step(every)
        if sim.step_count > burn:
            x = sim.positions[flank:flank + n]
            pairs = cKDTree(x).query_pairs(max(cutoffs), output_type="ndarray")
            i, j = pairs[:, 0], pairs[:, 1]
            d2 = np.sum((x[i] - x[j]) ** 2, axis=1)
            row = rows[samples]
            for k, cutoff in enumerate(cutoffs):
                near = d2 < cutoff * cutoff
                ps[k] += np.bincount(j[near] - i[near], minlength=n)
                seen = np.sum((x - x[promoter]) ** 2, axis=1) < cutoff * cutoff
                view[k] += seen
                if k == map_index:
                    keep = near & (i < nb * block) & (j < nb * block)
                    coarse += np.bincount((i[keep] // block) * nb + j[keep] // block, minlength=nb * nb)
                    gap = j[near] - i[near]
                    row[SERIES_INDEX["contacts_short"]] = np.count_nonzero((gap >= short[0]) & (gap <= short[1])) / n
                    row[SERIES_INDEX["contacts_long"]] = np.count_nonzero((gap >= long_[0]) & (gap <= long_[1])) / n
                    row[SERIES_INDEX["sox2_scr_contacts"]] = np.count_nonzero(seen[scr_beads])
            for k, s in enumerate(R2_SEPARATIONS):
                value = float(np.mean(np.sum((x[s:] - x[:-s]) ** 2, axis=1)))
                r2[k] += value
                row[SERIES_INDEX[f"r2_{s}"]] = value
            if shells:
                shell_now[:len(R2_SEPARATIONS)] += shell_sums(x, R2_SEPARATIONS, sphere, shells, cutoffs[0])
                if held is not None:
                    region = x[max(0, held - HELD_HALF_WIDTH):held + HELD_HALF_WIDTH + 1]
                    shell_now[len(R2_SEPARATIONS):] += shell_sums(region, R2_SEPARATIONS, sphere, shells, cutoffs[0])
                edges = shell_edges(shells)
            for k, name in enumerate(names):
                a, b = labels[name]
                delta = x[a] - x[b]
                square = float(delta @ delta)
                if shells:
                    middle = x[(a + b) // 2]
                    shell = min(shells - 1, int(np.searchsorted(edges, math.sqrt(float(middle @ middle)) / sphere, side="left")))
                    label_now[k, shell] += (square, 1.0)
                hist3[k][min(HIST_BINS - 1, int(math.sqrt(square) / HIST_WIDTH))] += 1
                hist2[k][min(HIST_BINS - 1, int(math.hypot(delta[0], delta[1]) / HIST_WIDTH))] += 1
                tracks[k, samples] = delta
                if f"d2_{name}" in SERIES_INDEX:
                    row[SERIES_INDEX[f"d2_{name}"]] = square
            centred = x - x.mean(axis=0)
            row[SERIES_INDEX["rg2"]] = float(np.mean(np.sum(centred * centred, axis=1)))
            loops = [right - left for left, right in sim.cohesin]      # every extruder of the chain, flanks included
            loop_sum += float(sum(loops))
            loop_count += len(loops)
            row[SERIES_INDEX["mean_loop"]] = float(np.mean(loops)) if loops else 0.0
            samples += 1
            if shells and samples % int(params["partial_every"]) == 0:
                shell_blocks = np.concatenate([shell_blocks, shell_now[None]])
                shell_now = np.zeros_like(shell_now)
                label_blocks = np.concatenate([label_blocks, label_now[None]])
                label_now = np.zeros_like(label_now)
            seconds_per_step = (wall + time.perf_counter() - clock) / max(1, sim.step_count)
            if samples % int(params["partial_every"]) == 0:
                save_partial(observables())
        if store and time.perf_counter() - last_save > pause and sim.step_count + every <= total:
            write_checkpoint()
            last_save = time.perf_counter()
    if store:
        write_checkpoint()
    return observables()


# --- reference data -------------------------------------------------------

def _nanmean(values, axis=None):
    """Mean over finite entries; NaN (without a warning) where there are none."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(values, axis=axis)


def _microc():
    """Balanced Micro-C of the window (dense, NaN where a bin has no weight) and P(s)."""
    data = np.load(REFERENCE / "microc_window_1kb.npz")
    weight = data["weight"]
    n = weight.size
    matrix = np.zeros((n, n))
    i, j = data["i"].astype(int), data["j"].astype(int)
    matrix[i, j] = data["count"] * weight[i] * weight[j]
    matrix = matrix + np.triu(matrix, 1).T
    valid = np.isfinite(weight)
    matrix[~valid, :] = np.nan
    matrix[:, ~valid] = np.nan
    with (REFERENCE / "microc_ps_1kb.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    ps = np.array([float(r["balanced_frequency"]) if r["balanced_frequency"] else np.nan for r in rows])
    return matrix, ps


def _coarsen(matrix, block):
    """Mean over the valid 1 kb pixels (separation >= 1) of each block x block cell."""
    nb = matrix.shape[0] // block
    m = matrix[:nb * block, :nb * block].copy()
    np.fill_diagonal(m, np.nan)
    cells = m.reshape(nb, block, nb, block)
    return _nanmean(cells, axis=(1, 3))


def _model_matrix(record):
    """Coarse contact probability per bead pair from one run's counts."""
    block, n = record["map_bin"], record["beads"]
    nb = n // block
    counts = np.asarray(record["coarse_map"], dtype=float).reshape(nb, nb)
    counts = counts + np.triu(counts, 1).T
    pairs = np.full((nb, nb), float(block * block))
    np.fill_diagonal(pairs, block * (block - 1) / 2)
    return counts / pairs / record["samples"]


def _expected(coarse):
    nb = coarse.shape[0]
    return np.array([_nanmean(np.diagonal(coarse, k)) for k in range(nb)])


def _log_ratio(coarse):
    expected = _expected(coarse)
    nb = coarse.shape[0]
    index = np.abs(np.subtract.outer(np.arange(nb), np.arange(nb)))
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log2(coarse / expected[index])


def _insulation(coarse, width):
    nb = coarse.shape[0]
    values = np.full(nb, np.nan)
    for k in range(width, nb - width):
        square = coarse[k - width:k, k:k + width]
        if np.isfinite(square).mean() > 0.5:
            values[k] = _nanmean(square)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log2(values / _nanmean(values))


def _slope(separation, probability, low, high):
    keep = (separation >= low) & (separation <= high) & np.isfinite(probability) & (probability > 0)
    if keep.sum() < 3:
        return None
    return float(np.polyfit(np.log(separation[keep]), np.log(probability[keep]), 1)[0])


def _log_bins(low, high, count):
    edges = np.unique(np.round(np.geomspace(low, high, count + 1)).astype(int))
    return list(zip(edges[:-1], edges[1:]))


def _binned(curve, bins):
    return np.array([_nanmean(curve[a:b]) if b > a else np.nan for a, b in bins])


def _model_ps(record, k):
    n = record["beads"]
    counts = np.asarray(record["ps"][k], dtype=float)
    return counts / np.maximum(1, n - np.arange(n)) / record["samples"]


def _correlation(a, b, keep):
    keep = keep & np.isfinite(a) & np.isfinite(b)
    if keep.sum() < 10:
        return None, int(keep.sum())
    return float(np.corrcoef(a[keep], b[keep])[0, 1]), int(keep.sum())


def _distance_statistics(histogram, width):
    counts = np.asarray(histogram, dtype=float)
    centers = (np.arange(counts.size) + 0.5) * width
    total = counts.sum()
    mean = float((counts * centers).sum() / total)
    cumulative = np.cumsum(counts) / total
    k = int(np.searchsorted(cumulative, 0.5))
    below = cumulative[k - 1] if k else 0.0
    median = float((k + (0.5 - below) / max(cumulative[k] - below, 1e-12)) * width)
    return mean, median


def _mean_square(histogram, width):
    counts = np.asarray(histogram, dtype=float)
    centers = (np.arange(counts.size) + 0.5) * width
    return float((counts * centers ** 2).sum() / counts.sum())


def _chain_r2(record, separation):
    """Chain-averaged <R^2> at a separation, interpolated on the recorded ones (log-log)."""
    seps = np.asarray(record["r2_separations"], dtype=float)
    r2 = np.asarray(record["r2_sum"], dtype=float) / record["samples"]
    return float(np.exp(np.interp(math.log(separation), np.log(seps), np.log(r2))))


def _floor_r2(record):
    """Mean square distance (units^2) of the 14 kb pair that stands in for the deletion line."""
    if "alexander_short" in record["hist3"]:
        return _mean_square(record["hist3"]["alexander_short"], record["hist_width"])
    return _chain_r2(record, 14)       # runs made before the pair was recorded


def _relaxation(record, pair):
    """Fraction of the pair's two-point plateau reached at each lag, above the 14 kb pair.

    (MSD_pair - MSD_short) / (2 (R2_pair - R2_short)): 0 at lag zero, 1 once the
    separation vector has lost its memory. Dimensionless, so it tests the clock's
    time and not its length.
    """
    msd = record.get("msd")
    if not msd or pair not in msd["pairs"] or "alexander_short" not in msd["pairs"] or not msd["lag_units"]:
        return None
    one, short = msd["pairs"][pair], msd["pairs"]["alexander_short"]
    width = record["hist_width"]
    plateau = 2.0 * (_mean_square(record["hist3"][pair], width) - _floor_r2(record))
    excess = np.asarray(one["sum"]) / np.asarray(one["count"]) - np.asarray(short["sum"]) / np.asarray(short["count"])
    return np.asarray(msd["lag_units"], dtype=float), excess / plateau


def _pool(results, case_id):
    return [r["observables"] for r in results if r["case"]["id"] == case_id and r["observables"].get("samples")]


def analyze(params, results):
    checks, findings, figures, summary = [], [], [], {}
    annotation = sox2_annotation()
    measured = json.loads((REFERENCE / "measurements.json").read_text(encoding="utf-8"))
    tracking = json.loads((REFERENCE / "alexander2019_tracking.json").read_text(encoding="utf-8"))
    microc, microc_ps = _microc()
    nm = KB1_CLOCK["length_nm_per_unit"]
    block = int(params["map_bin"])
    data_coarse = _coarsen(microc, block)
    data_ratio = _log_ratio(data_coarse)
    separation = np.arange(microc_ps.size, dtype=float)
    reach = int(params.get("long_range_kb", 500))          # largest separation compared with data
    long_key = f"50-{reach}"
    data_slopes = {"5-50": _slope(separation, microc_ps, 5, 50), long_key: _slope(separation, microc_ps, 50, reach)}
    bins = _log_bins(2, 1000, 18)
    centers = [math.sqrt(a * (b - 1)) if b - 1 > a else float(a) for a, b in bins]
    reference_bin = int(np.argmin(np.abs(np.log(np.asarray(centers) / 10.0))))
    data_binned = _binned(microc_ps, bins)
    data_binned = data_binned / data_binned[reference_bin]
    summary["microc"] = {"slopes": data_slopes, "file": annotation["microc"]["file"]}
    summary["clock"] = KB1_CLOCK
    pooled = {name: _pool(results, name) for name in CASES}
    main = "extrusion" if pooled["extrusion"] else next((name for name in CASES if pooled[name]), None)
    if main is None:
        return {"checks": [], "findings": ["No finished run."], "figures": [], "summary": summary}
    cutoffs = pooled[main][0]["cutoffs"]
    k_main = cutoffs.index(pooled[main][0]["map_cutoff"])
    promoter = pooled[main][0]["promoter"]
    prediction = ("Prediction: no model parameter was fitted to this locus. ")
    ps_series = [series("Micro-C (Hsieh 2020), 10 Mb around Sox2", centers, data_binned.tolist(), role="experiment",
                        style="connected")]
    per_case = {}
    for name, records in pooled.items():
        if not records:
            continue
        entry = {"replicas": len(records), "samples": int(sum(r["samples"] for r in records)),
                 "seconds_per_step": records[0]["seconds_per_step"], "mean_loop_kb": records[0]["mean_loop_kb"]}
        slopes = {}
        for k, cutoff in enumerate(cutoffs):
            curves = [_model_ps(r, k) for r in records]
            slopes[str(cutoff)] = {
                key: mean_sem([s for s in (_slope(separation[:len(c)], c, *span) for c in curves) if s is not None])
                for key, span in (("5-50", (5, 50)), (long_key, (50, reach)))}
        entry["ps_slopes"] = slopes
        curve = np.mean([_model_ps(r, k_main) for r in records], axis=0)
        binned = _binned(curve, bins)
        binned = binned / binned[reference_bin]
        with np.errstate(divide="ignore", invalid="ignore"):
            difference = np.log10(binned / data_binned)
        entry["ps_log10_rms_difference"] = float(np.sqrt(np.nanmean(difference[np.isfinite(difference)] ** 2)))
        entry["ps_relative_to_10kb"] = dict(zip([f"{c:.0f} kb" for c in centers], np.round(binned, 5).tolist()))
        seps = records[0]["r2_separations"]
        r2 = np.mean([np.asarray(r["r2_sum"]) / r["samples"] for r in records], axis=0)
        entry["r2_per_kb"] = dict(zip([str(s) for s in seps], np.round(r2 / np.asarray(seps), 3).tolist()))
        matrices = [_model_matrix(r) for r in records]
        coarse = np.mean(matrices, axis=0)
        entry["_coarse"], entry["_curve"] = coarse, curve
        half = len(matrices) // 2
        entry["_halves"] = (np.mean(matrices[:half], axis=0), np.mean(matrices[half:], axis=0)) if half else None
        distances = {}
        width = records[0]["hist_width"]
        floors = [_floor_r2(r) for r in records]
        for label in PAIRS:
            if label not in records[0]["hist3"]:
                continue
            per_replica = [_distance_statistics(r["hist3"][label], width) for r in records]
            per_replica_2d = [_distance_statistics(r["hist2"][label], width) for r in records]
            squares = [_mean_square(r["hist3"][label], width) for r in records]
            mean3, sem3 = mean_sem([m for m, _ in per_replica])
            median2, sem2 = mean_sem([m for _, m in per_replica_2d])
            square, square_sem = mean_sem(squares)
            excess, excess_sem = mean_sem([a - b for a, b in zip(squares, floors)])
            distances[label] = {"beads": records[0]["labels"][label], "mean_3d_nm": mean3 * nm,
                                "mean_3d_nm_sem": None if sem3 is None else sem3 * nm,
                                "median_2d_nm": median2 * nm, "median_2d_nm_sem": None if sem2 is None else sem2 * nm,
                                "mean_square_nm2": square * nm * nm,
                                "mean_square_nm2_sem": None if square_sem is None else square_sem * nm * nm,
                                "excess_mean_square_nm2": excess * nm * nm,
                                "excess_mean_square_nm2_sem": None if excess_sem is None else excess_sem * nm * nm}
        entry["floor_mean_square_nm2"] = float(np.mean(floors)) * nm * nm
        # The same quantity averaged over every pair of the window at that separation: far less
        # noisy than one pair, and blind to where the pair sits.
        average, average_sem = mean_sem([_chain_r2(r, 125) - _chain_r2(r, 14) for r in records])
        entry["window_average_added_by_111kb_nm2"] = average * nm * nm
        entry["window_average_added_by_111kb_nm2_sem"] = None if average_sem is None else average_sem * nm * nm
        entry["floor_from"] = ("the recorded 14 kb pair" if "alexander_short" in records[0]["hist3"]
                               else "the chain-averaged <R^2> at 14 kb (pair not recorded in these runs)")
        curves = [c for c in (_relaxation(r, "alexander_sox2_scr") for r in records) if c is not None]
        if curves:
            shortest = min(len(c[0]) for c in curves)
            fractions = np.array([c[1][:shortest] for c in curves])
            entry["_relaxation"] = (curves[0][0][:shortest] * KB1_CLOCK["time_s_per_unit"], fractions.mean(axis=0),
                                    fractions.std(axis=0, ddof=1) / math.sqrt(len(curves)) if len(curves) > 1 else None)
        entry["distances"] = distances
        per_case[name] = entry
        if name in ("extrusion", "bare"):
            ps_series.append(series({"extrusion": "Model, cohesin and CTCF", "bare": "Model, bare chain"}[name],
                                    centers, binned.tolist(), group=name, style="connected"))
    summary["cases"] = {name: {k: v for k, v in entry.items() if not k.startswith("_")} for name, entry in per_case.items()}
    figures.append(figure("contact_decay", "Contact frequency against genomic separation (1 at 10 kb)",
                          x_label="separation (kb)", y_label="contact frequency relative to 10 kb",
                          x_scale="log", y_scale="log", series=ps_series,
                          note=f"Model contact radius {cutoffs[k_main]:g} bead diameters "
                               f"({cutoffs[k_main] * nm:.0f} nm at the 1 kb clock). Micro-C is balanced with the "
                               "file's own weights. Both curves are divided by their value near 10 kb."))

    entry = per_case[main]
    main_label = {"extrusion": "cohesin and CTCF", "bare": "bare chain", "extrusion_ep": "cohesin, CTCF and E-P well",
                  "extrusion_half_dt": "cohesin and CTCF, half the time step"}[main]
    for key, span in (("5-50", "5-50 kb"), (long_key, f"{long_key} kb")):
        value, sem = entry["ps_slopes"][str(cutoffs[k_main])][key]
        checks.append(check(f"decay_slope_{key.replace('-', '_')}kb", f"Contact decay exponent, {span} ({main_label})",
                            value, data_slopes[key], evidence=EXPERIMENTAL, sem=sem,
                            low=round(data_slopes[key] - 0.15, 3), high=round(data_slopes[key] + 0.15, 3), unit="log-log slope",
                            note=prediction + f"Window: the Micro-C exponent +/- 0.15. Contact radius "
                                              f"{cutoffs[k_main]:g}; other radii are in the summary."))
    checks.append(check("decay_shape", f"Contact decay 2 kb - 1 Mb against Micro-C ({main_label})",
                        entry["ps_log10_rms_difference"], 0.0, evidence=EXPERIMENTAL, low=0.0, high=0.15,
                        unit="rms log10 ratio", note=prediction + "Both curves set to 1 near 10 kb; 0.15 is a factor 1.4."))

    model_ratio = _log_ratio(entry["_coarse"])
    nb = model_ratio.shape[0]
    index = np.arange(nb)
    gap = np.abs(np.subtract.outer(index, index)) * block
    centre = promoter // block
    inside = (np.abs(index - centre) * block <= 500)
    region = np.logical_and.outer(inside, inside) & (gap >= 20) & (gap <= reach) & np.triu(np.ones((nb, nb), bool), 1)
    r_map, used = _correlation(model_ratio, data_ratio, region)
    checks.append(check("map_correlation", f"Distance-normalized map, 20-{reach} kb within 500 kb of Sox2 ({main_label})",
                        r_map, 1.0, evidence=EXPERIMENTAL, low=0.3, high=None, unit="Pearson r of log2(observed/expected)",
                        note=prediction + f"{block} kb cells, {used} cells with contacts in both maps."))
    width = max(2, 100 // block)
    ins_model, ins_data = _insulation(entry["_coarse"], width), _insulation(data_coarse, width)
    r_ins, _ = _correlation(ins_model, ins_data, inside)
    checks.append(check("insulation_correlation", f"Insulation profile within 500 kb of Sox2 ({main_label})",
                        r_ins, 1.0, evidence=EXPERIMENTAL, low=0.5, high=None, unit="Pearson r",
                        note=prediction + "Mean contact across each position between the 100 kb on either side."))
    if entry["_halves"]:
        # How well the model's own map repeats: one half of the replicas against the other.
        first, second = entry["_halves"]
        r_map_self, _ = _correlation(_log_ratio(first), _log_ratio(second), region)
        r_ins_self, _ = _correlation(_insulation(first, width), _insulation(second, width), inside)
        summary["map_reproducibility"] = {"replicas": entry["replicas"], "map_half_against_half": r_map_self,
                                          "insulation_half_against_half": r_ins_self}
        if r_map_self is not None and r_ins_self is not None:
            limited = [name for name, value, floor in (("map", r_map_self, 0.3), ("insulation profile", r_ins_self, 0.5))
                       if value < floor]
            findings.append("Model against itself (half of the replicas against the other half): r = {:.2f} for the "
                            "distance-normalized map and {:.2f} for the insulation profile.{}".format(
                                r_map_self, r_ins_self,
                                " That is below the pass mark of the {} check{}, so at this run length a failure "
                                "there says the run is too short, not that the model is wrong.".format(
                                    " and ".join(limited), "s" if len(limited) > 1 else "") if limited else ""))
    kb = (index - centre) * block
    figures.append(figure("insulation", "Insulation around Sox2", x_label="position relative to the Sox2 start (kb)",
                          y_label="log2 insulation (lower = stronger boundary)",
                          series=[series("Micro-C", kb[inside].tolist(), ins_data[inside].tolist(), role="experiment",
                                         style="line"),
                                  series(f"Model, {main_label}", kb[inside].tolist(), ins_model[inside].tolist(),
                                         group=main, style="line")],
                          note="The SCR lies 105-112 kb to the right of the Sox2 start."))

    # Sox2 promoter - SCR contact relative to the contact expected at that separation.
    scr = next(e for e in annotation["elements"] if e["id"] == "SCR")
    scr_beads = np.arange(bead_of(annotation, scr["start"]), bead_of(annotation, scr["end"] - 1) + 1)
    promoter_beads = np.arange(promoter - 1, promoter + 2)
    gaps = np.abs(np.subtract.outer(promoter_beads, scr_beads))
    data_pixels = microc[np.ix_(promoter_beads, scr_beads)]
    usable = np.isfinite(data_pixels)
    data_enrichment = float(np.nansum(data_pixels) / np.sum(microc_ps[gaps][usable]))
    enrichment = {"microc": data_enrichment}
    for name, case_entry in per_case.items():
        records = pooled[name]
        # The stored promoter view gives 1 kb contacts from the promoter bead only.
        views = np.mean([np.asarray(r["view"][k_main], dtype=float) / r["samples"] for r in records], axis=0)
        expected = case_entry["_curve"][np.abs(scr_beads - promoter)]
        enrichment[name] = float(views[scr_beads].sum() / expected.sum())
        each = [float((np.asarray(r["view"][k_main], dtype=float) / r["samples"])[scr_beads].sum() / expected.sum())
                for r in records]
        case_entry["enrichment_per_replica"] = each
        summary["cases"][name]["sox2_scr_enrichment_per_replica"] = each
    summary["sox2_scr_contact_enrichment"] = enrichment
    logs = [math.log2(value / data_enrichment) for value in per_case[main]["enrichment_per_replica"] if value > 0]
    enrichment_sem = mean_sem(logs)[1] if len(logs) > 1 else None
    checks.append(check("sox2_scr_enrichment", f"Sox2 promoter - SCR contact over expectation ({main_label})",
                        math.log2(enrichment[main] / data_enrichment) if enrichment[main] > 0 else None, 0.0,
                        evidence=EXPERIMENTAL, sem=enrichment_sem, low=-0.585, high=0.585, unit="log2(model / Micro-C)",
                        note=prediction + f"Micro-C enrichment {data_enrichment:.2f}, model {enrichment[main]:.2f} "
                                          "(pooled replicas; the standard error is over replicas); window: within a "
                                          "factor 1.5."))
    offsets = np.arange(-300, 301, block)
    view_series = []
    with np.errstate(divide="ignore", invalid="ignore"):
        data_row = np.array([data_ratio[centre, centre + o // block] for o in offsets])
        model_row = np.array([model_ratio[centre, centre + o // block] for o in offsets])
    far = np.abs(offsets) >= 15
    view_series.append(series("Micro-C", offsets[far].tolist(), data_row[far].tolist(), role="experiment", style="line"))
    view_series.append(series(f"Model, {main_label}", offsets[far].tolist(), model_row[far].tolist(), group=main,
                              style="line"))
    figures.append(figure("promoter_view", "Contacts of the Sox2 promoter relative to expectation",
                          x_label="position relative to the Sox2 start (kb)", y_label="log2(observed / expected)",
                          series=view_series, bands=[band("SCR", role="reference", x=(105, 112))],
                          note=f"{block} kb cells; expectation is the mean at the same separation in the same map."))

    # Distances in nanometres and relaxation in seconds.
    platania = measured["sox2_scr_live_distance_platania2024"]
    lines = tracking["lines"]
    d = entry["distances"]
    first = pooled[main][0]
    filler = first.get("particles", 0) - first.get("chain_beads", first["beads"])
    conditional = (f"Conditional on {nm} nm per bead ({KB1_CLOCK['status']}) and on "
                   + (f"a {first['chain_beads'] / 1000:g} Mb chain among {filler} inert filler beads{_filler_form(first)}. " if filler > 0
                      else f"one {first.get('chain_beads', first['beads']) / 1000:g} Mb chain in its own sphere. "))
    floor_note = ("Both sides are mean square 3D distances above the pair that is 14 kb apart (Alexander's line with "
                  "1-112 kb deleted; in the model " + entry["floor_from"] + "). ")
    data = lines["Sox2-SCR_ESC"]
    checks.append(check("excess_distance_sox2_scr", f"Sox2 - SCR labels: mean square distance added by 111 kb ({main_label})",
                        d["alexander_sox2_scr"]["excess_mean_square_nm2"], data["excess_mean_square_nm2"],
                        evidence=EXPERIMENTAL, sem=d["alexander_sox2_scr"]["excess_mean_square_nm2_sem"],
                        low=round(data["excess_mean_square_nm2"] - 2 * data["excess_mean_square_nm2_sem"]),
                        high=round(data["excess_mean_square_nm2"] + 2 * data["excess_mean_square_nm2_sem"]), unit="nm^2",
                        note=prediction + conditional + floor_note + "Window: the measurement +/- 2 standard errors "
                             "(bootstrap over loci)."))
    data_ratio_control = lines["Control-Control_ESC"]["excess_mean_square_nm2"] / data["excess_mean_square_nm2"]
    ratio = d["alexander_control"]["excess_mean_square_nm2"] / d["alexander_sox2_scr"]["excess_mean_square_nm2"]
    checks.append(check("control_pair_farther", f"Control pair across the SCR boundary against Sox2 - SCR ({main_label})",
                        ratio, data_ratio_control, evidence=EXPERIMENTAL, low=1.0, high=None,
                        unit="ratio of added mean square distance",
                        note=prediction + floor_note + f"Measured ratio {data_ratio_control:.2f} for labels 43 kb and "
                             "164 kb beyond the Sox2 start against the Sox2 - SCR labels, at nearly the same genomic "
                             "separation. Only the direction (above 1) is required; the length scale cancels."))
    findings.append("Averaged over every pair of the window, 111 kb adds {:.0f} +/- {:.0f} thousand nm^2 of mean square "
                    "distance ({}); the three measured pairs add {:.0f}, {:.0f} and {:.0f} thousand.".format(
                        entry["window_average_added_by_111kb_nm2"] / 1000,
                        (entry["window_average_added_by_111kb_nm2_sem"] or 0) / 1000, main_label,
                        *(lines[ALEXANDER_LINES[k]]["excess_mean_square_nm2"] / 1000 for k in ALEXANDER_LINES)))
    if "bare" in per_case and main != "bare":
        bare = per_case["bare"]["distances"]
        if "alexander_control" in bare and bare["alexander_sox2_scr"]["excess_mean_square_nm2"] > 0:
            findings.append("In the bare chain every pair at one separation is equivalent, yet the same ratio of the "
                            "control pair to the Sox2 - SCR pair comes out at {:.2f} there: that is the scatter between "
                            "single pairs at this run length, and the ratio with cohesin ({:.2f}) has to be read "
                            "against it.".format(bare["alexander_control"]["excess_mean_square_nm2"]
                                                 / bare["alexander_sox2_scr"]["excess_mean_square_nm2"], ratio))
    checks.append(check("distance_platania", f"Median 2D distance of the Platania 2024 labels ({main_label})",
                        d["platania_sox2_scr"]["median_2d_nm"], platania["median_2d_distance_live_nm"],
                        evidence=EXPERIMENTAL, sem=d["platania_sox2_scr"]["median_2d_nm_sem"],
                        low=round(0.8 * platania["median_2d_distance_live_nm"], 1),
                        high=round(1.2 * platania["median_2d_distance_live_nm"], 1),
                        unit="nm", note=prediction + conditional + "No localization error is added. "
                                                                   "Window: the measured live median +/- 20%."))
    # Mean square distances side by side. Platania's median 2D distance is turned into a mean square 3D
    # distance as for a Gaussian coil (1.5 x median^2 / ln 2); the model values make no such assumption.
    platania_square = 1.5 * platania["median_2d_distance_live_nm"] ** 2 / math.log(2)
    categories = ["Sox2-SCR (Alexander)", "Control pair (Alexander)", "SCR-control (Alexander)", "Sox2-SCR (Platania)"]
    measured_values = [lines[ALEXANDER_LINES[k]]["excess_mean_square_nm2"] / 1000 for k in ALEXANDER_LINES]
    measured_sem = [lines[ALEXANDER_LINES[k]]["excess_mean_square_nm2_sem"] / 1000 for k in ALEXANDER_LINES]
    distance_series = [series("Measured", categories, measured_values + [platania_square / 1000], role="experiment",
                              low=[v - e for v, e in zip(measured_values, measured_sem)] + [None],
                              high=[v + e for v, e in zip(measured_values, measured_sem)] + [None])]
    for name in ("extrusion", "bare", "extrusion_ep"):
        if name in per_case:
            dd = per_case[name]["distances"]
            values = [dd[k]["excess_mean_square_nm2"] / 1000 for k in ALEXANDER_LINES] \
                + [dd["platania_sox2_scr"]["mean_square_nm2"] / 1000]
            errors = [(dd[k]["excess_mean_square_nm2_sem"] or 0) / 1000 for k in ALEXANDER_LINES] \
                + [(dd["platania_sox2_scr"]["mean_square_nm2_sem"] or 0) / 1000]
            distance_series.append(series(
                {"extrusion": "Model, cohesin and CTCF", "bare": "Model, bare chain",
                 "extrusion_ep": "Model, with E-P well"}[name], categories, values, group=name,
                low=[v - e for v, e in zip(values, errors)], high=[v + e for v, e in zip(values, errors)]))
    figures.append(figure("distances", "Mean square distance of the labelled pairs", x_label="pair",
                          y_label="mean square 3D distance (1,000 nm^2)", categories=categories, series=distance_series,
                          note=f"Model lengths use {nm} nm per bead (needs review). Alexander pairs: above the pair "
                               "14 kb apart, +/- 1 standard error. Platania: converted from the median 2D distance as "
                               "for a Gaussian coil, nothing subtracted."))
    summary["alexander2019"] = {name: {key: line[key] for key in ("genomic_separation_kb", "loci", "mean_3d_nm",
                                                                 "mean_square_3d_nm2", "mean_square_3d_nm2_sem")}
                                | {key: line[key] for key in ("excess_mean_square_nm2", "excess_mean_square_nm2_sem")
                                   if key in line} for name, line in lines.items()}
    summary["platania2024_mean_square_3d_nm2_if_gaussian"] = platania_square

    # Two-point relaxation in seconds: how fast the Sox2 - SCR vector loses its memory.
    lag_s = np.asarray(tracking["msd_lag_s"])
    data_plateau = 2.0 * data["excess_mean_square_nm2"]
    data_fraction = np.asarray(data["excess_two_point_msd_nm2"]) / data_plateau
    data_fraction_sem = np.asarray(data["excess_two_point_msd_nm2_sem"]) / data_plateau
    relaxation_series = [series("Measured (Alexander 2019)", lag_s.tolist(), data_fraction.tolist(), role="experiment",
                                low=(data_fraction - data_fraction_sem).tolist(),
                                high=(data_fraction + data_fraction_sem).tolist(), style="connected")]
    summary["alexander2019_relaxation"] = {"lag_s": lag_s.tolist(), "fraction": data_fraction.tolist()}
    reached = False
    for name in ("extrusion", "bare", "extrusion_ep"):
        if name in per_case and "_relaxation" in per_case[name]:
            times, fraction, sem = per_case[name]["_relaxation"]
            per_case[name]["relaxation"] = {"lag_s": times.tolist(), "fraction": fraction.tolist()}
            summary["cases"][name]["relaxation"] = per_case[name]["relaxation"]
            relaxation_series.append(series(
                {"extrusion": "Model, cohesin and CTCF", "bare": "Model, bare chain",
                 "extrusion_ep": "Model, with E-P well"}[name], times.tolist(), fraction.tolist(), group=name,
                style="connected", low=None if sem is None else (fraction - sem).tolist(),
                high=None if sem is None else (fraction + sem).tolist()))
            tested = main if params["time_compression"] == 1 else "bare"    # compression does not touch a bare chain
            if name == tested and times[-1] >= 100.0:
                reached = True
                at = float(np.interp(100.0, times, fraction))
                expected = float(np.interp(100.0, lag_s, data_fraction))
                tested_label = main_label if tested == main else "bare chain"
                checks.append(check("relaxation_100s", f"Sox2 - SCR two-point relaxation reached at 100 s ({tested_label})",
                                    at, expected, evidence=EXPERIMENTAL, low=round(0.5 * expected, 3),
                                    high=round(2.0 * expected, 3), unit="fraction of plateau",
                                    note=prediction + f"Conditional on {KB1_CLOCK['time_s_per_unit'] * 1000:.2f} ms per "
                                         f"time unit ({KB1_CLOCK['status']}). (MSD of the Sox2 - SCR separation vector "
                                         "minus that of the 14 kb pair) / (twice the added mean square distance). "
                                         "Window: within a factor 2 of the measurement."))
    if len(relaxation_series) > 1:
        figures.append(figure("relaxation", "How fast the Sox2 - SCR separation loses its memory",
                              x_label="lag (s)", y_label="fraction of the two-point plateau", x_scale="log",
                              series=relaxation_series,
                              note=f"Model time uses {KB1_CLOCK['time_s_per_unit'] * 1000:.2f} ms per unit (needs "
                                   "review). Both curves: two-point MSD above the 14 kb pair, over twice the added "
                                   "mean square distance. Error bars +/- 1 standard error."))
    for name in ("bare", "extrusion"):
        if not reached and name in per_case and "relaxation" in per_case[name]:
            curve = per_case[name]["relaxation"]
            findings.append("Relaxation, {}: the model's Sox2 - SCR separation has reached {:.2f} of its two-point "
                            "plateau at {:.2g} s (its longest lag here); the measurement is at {:.2f} at 20 s.".format(
                                "bare chain" if name == "bare" else "cohesin and CTCF, extrusion compressed",
                                curve["fraction"][-1], curve["lag_s"][-1], float(data_fraction[0])))
    if not reached:
        findings.append("Two-point relaxation against Alexander 2019 is not tested at this scale: it needs lags of "
                        "100 s (about {:.0f} time units). Measured fraction of the "
                        "plateau: {:.2f} at 100 s and {:.2f} at 1,000 s.".format(
                            100.0 / KB1_CLOCK["time_s_per_unit"], float(np.interp(100.0, lag_s, data_fraction)),
                            float(np.interp(1000.0, lag_s, data_fraction))))

    if "bare" in per_case and "extrusion" in per_case:
        b, e = per_case["bare"]["distances"], per_case["extrusion"]["distances"]
        findings.append("Extrusion changes the mean 3D distance of the Sox2 - SCR labels from {:.0f} to {:.0f} nm and "
                        "the Platania median 2D distance from {:.0f} to {:.0f} nm.".format(
                            b["alexander_sox2_scr"]["mean_3d_nm"], e["alexander_sox2_scr"]["mean_3d_nm"],
                            b["platania_sox2_scr"]["median_2d_nm"], e["platania_sox2_scr"]["median_2d_nm"]))
    slope_short, _ = entry["ps_slopes"][str(cutoffs[k_main])]["5-50"]
    slope_long, _ = entry["ps_slopes"][str(cutoffs[k_main])][long_key]
    findings.append("Contact decay exponent ({}): {:.2f} at 5-50 kb and {:.2f} at {} kb; Micro-C {:.2f} and {:.2f}."
                    .format(main_label, slope_short, slope_long, long_key, data_slopes["5-50"], data_slopes[long_key]))
    findings.append("Alexander's labels are {:.0f} nm apart on average with 14 kb between them and {:.0f} nm with 125 kb. "
                    "Taking the difference of mean squares, 111 kb adds {:.0f} thousand nm^2; Platania's median 2D "
                    "distance corresponds to {:.0f} thousand nm^2 for 114 kb. The raw distances of the two studies "
                    "disagree; these two numbers agree.".format(
                        lines[tracking["floor_line"]]["mean_3d_nm"], data["mean_3d_nm"],
                        data["excess_mean_square_nm2"] / 1000, platania_square / 1000))
    record = pooled[main][0]
    if params["time_compression"] != 1:
        findings.append("Extrusion and unloading ran {:g} times faster than the 1 kb clock allows (processivity "
                        "unchanged), with dt {:g}. Loops then turn over faster relative to chain motion than "
                        "they should.".format(params["time_compression"], params["dt"]))
    wall = 1.2 * record.get("confinement_radius", sphere_radius(record.get("chain_beads", record["beads"]))) ** 2
    chain = np.mean([_chain_r2(r, 125) for r in pooled[main]])
    findings.append("Confinement: two random points in the model's sphere are {:.0f} thousand nm^2 apart (mean square); "
                    "beads 125 kb apart are {:.0f} thousand nm^2 apart on average over the window ({}).{}"
                    .format(wall * nm * nm / 1000, chain * nm * nm / 1000, main_label,
                            " At this separation the sphere that stands in for the rest of the nucleus, not the "
                            "chain, sets the distance." if chain > 0.8 * wall else ""))
    summary["confinement"] = {"sphere_mean_square_nm2": wall * nm * nm, "chain_mean_square_125kb_nm2": chain * nm * nm}
    # Rouse time of a free 125-bead segment with the large chain's 2 bead^2 per bead: an estimate only.
    tau = 2 * 125 ** 2 / (3 * math.pi ** 2 * 0.08)
    sampled = record["time_done"] - record.get("burn_in_units", record["time_done"] * params["burn_in_fraction"])
    findings.append("Each replica sampled {:.0f} reduced time units ({:.0f} s) after burn-in, about {:.1f} Rouse times of "
                    "a free 125 kb segment (an estimate; measured relaxation times are listed where the runs "
                    "recorded them).".format(sampled, sampled * KB1_CLOCK["time_s_per_unit"], sampled / tau))
    summary["notes"] = ["Micro-C is compared by shape and ratio only; it does not give absolute contact probabilities.",
                        "One {:g} Mb chain in a density-0.3 sphere{}; a 2 Mb chain alone is confined beyond about "
                        "100 kb (docs/JUSUF2026.md).".format(
                            record.get("chain_beads", record["beads"]) / 1000,
                            " with {} inert filler beads{}".format(record["particles"] - record["chain_beads"],
                                                                     _filler_form(record))
                            if record.get("particles", 0) > record.get("chain_beads", record["beads"]) else ""),
                        "CTCF capture probability = max x s / (s + half), s = peak signal over the genome-wide median "
                        "(an assumption; parameters ctcf_max_capture and ctcf_half_signal)."]
    grade, details = grade_report(params, pooled, main, checks, [name for name in CASES if CASES[name]["extrusion"]])
    summary["sampling"] = grade
    summary["sampling_details"] = details
    label = grade["label"]
    unmet = [c for c in grade["criteria"] if c["id"] in grade["unmet"]]
    if label == "smoke":
        findings.insert(0, "SMOKE TEST. A pipeline test; its numbers are not evidence.")
    elif unmet:
        findings.insert(0, "PRELIMINARY (research-grade standard, version {}). {} of {} criteria are not met or not "
                           "assessed, so the checks below are not results: {}.".format(
                               grade["standard_version"], len(unmet), len(grade["criteria"]),
                               "; ".join("{} {}{}".format(
                                   c["id"].replace("_", " "), c["status"].replace("_", " "),
                                   "" if c["found"] is None else " ({} found, {} required)".format(c["found"], c["required"]))
                                   for c in unmet)))
    else:
        findings.insert(0, "Research grade (standard version {}): all {} criteria are met.".format(
            grade["standard_version"], len(grade["criteria"])))
    seconds = KB1_CLOCK["time_s_per_unit"]
    for name, entry in details.items():
        parts = []
        for key, what in (("relaxation_14kb", "14 kb"), ("relaxation_125kb", "120-125 kb")):
            row = entry.get(key)
            if not row:
                continue
            if row["tau"] is None:
                parts.append("{}: not reached, over {:.0f} s".format(what, row["lower_bound"] * seconds))
            else:
                parts.append("{}: {:.1f} s ({:.0f} time units{})".format(
                    what, row["tau"] * seconds, row["tau"],
                    "" if row["resolved"] else "; not resolved, the run is shorter than 10 of them"))
        if parts:
            findings.append("Measured relaxation of the label pairs' separation vectors, 1/e time ({}): {}.".format(
                {"bare": "bare chain", "extrusion": "cohesin and CTCF"}.get(name, name), "; ".join(parts)))
    return {"checks": checks, "findings": findings, "figures": figures, "summary": summary, "grade": label}
