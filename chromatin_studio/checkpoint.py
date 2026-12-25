"""Exact restart checkpoints.

A checkpoint holds the complete state of a running simulation: positions,
every reaction state, event buffers, counters and the random generators. A
run continued from one produces the same numbers as a run that was never
stopped, provided it continues with the same source code, the same library
versions and on the same machine; ``load`` refuses a checkpoint whose
recorded source or libraries differ unless told otherwise, and then the
continuation is a valid run but not the identical one.

This is different from a save-run export or a cluster bundle, which store
the configuration and summaries and restart the stochastic history.

Engines: the NumPy reference engine, the compiled engine (chromatin_studio.compiled)
and the OpenMM coupled engine (chromatin_studio.openmm_coupled; its checkpoint
also holds the OpenMM context and can only be loaded on the same platform,
device type and OpenMM build).

File layout: the line ``CSCHK 1``, an 8-byte big-endian header length, a JSON
header, then the pickled state. The header records the engine, step, time,
source and configuration hashes, library versions and the SHA-256 of the
state, which ``load`` verifies. The state is read with an unpickler that only
constructs this package's simulation classes, NumPy arrays and generators and
plain containers. Load only checkpoints you wrote yourself.
"""
from __future__ import annotations

import hashlib
import io
import json
import os
import pickle
import platform
import struct
import time
from pathlib import Path

import numpy as np

MAGIC = b"CSCHK 1\n"
# Modules whose code decides how a simulation advances.
SOURCE_MODULES = ("engine.py", "coupled.py", "compiled.py", "openmm_coupled.py", "transcription.py", "nucleus.py",
                  "chromatin_contacts.py", "neighbors.py", "checkpoint.py")
_ALLOWED = {
    ("numpy", "dtype"), ("numpy", "ndarray"),
    ("numpy._core.multiarray", "_reconstruct"), ("numpy.core.multiarray", "_reconstruct"),
    ("numpy._core.multiarray", "scalar"), ("numpy.core.multiarray", "scalar"),
    ("numpy._core.numeric", "_frombuffer"), ("numpy.core.numeric", "_frombuffer"),
    ("numpy.random._pcg64", "PCG64"), ("numpy.random._generator", "Generator"),
    ("numpy.random._pickle", "__bit_generator_ctor"), ("numpy.random._pickle", "__generator_ctor"),
    ("numpy.random.bit_generator", "SeedSequence"), ("numpy.random.bit_generator", "__pyx_unpickle_SeedSequence"),
    ("collections", "deque"), ("collections", "OrderedDict"), ("collections", "defaultdict"),
    ("builtins", "set"), ("builtins", "frozenset"), ("builtins", "slice"), ("builtins", "range"),
    ("builtins", "complex"), ("builtins", "bytearray"), ("builtins", "dict"), ("builtins", "list"),
    ("builtins", "tuple"),
}


class CheckpointError(RuntimeError):
    """The file is not a readable checkpoint."""


class CheckpointMismatch(CheckpointError):
    """The checkpoint was written by different source code or libraries."""


class _Unpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) in _ALLOWED:
            return super().find_class(module, name)
        if module.startswith("chromatin_studio.") and "." not in name:
            found = super().find_class(module, name)
            if isinstance(found, type):
                return found
        raise CheckpointError(f"The checkpoint refers to {module}.{name}, which a checkpoint may not contain.")


def source_hash():
    """SHA-256 over the modules that decide how a simulation advances."""
    digest = hashlib.sha256()
    folder = Path(__file__).resolve().parent
    for name in SOURCE_MODULES:
        digest.update(name.encode())
        digest.update((folder / name).read_bytes().replace(b"\r\n", b"\n"))
    return digest.hexdigest()


def config_hash(config):
    return hashlib.sha256(json.dumps(config, sort_keys=True, default=str).encode()).hexdigest()


def environment(engine):
    """Library versions and machine facts an exact continuation depends on."""
    import scipy

    facts = {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
             "machine": platform.machine(), "system": platform.system()}
    if engine == "compiled":
        import numba

        facts["numba"] = numba.__version__
        facts["processor"] = platform.processor() or platform.machine()
    if engine == "openmm-coupled":
        import openmm

        facts["openmm"] = openmm.version.full_version
    return facts


def _engine_and_state(simulation):
    from .engine import Simulation

    if isinstance(simulation, Simulation):
        if simulation.dynamics is not None:
            raise CheckpointError("A reference engine driven by an external dynamics adapter cannot be checkpointed; "
                                  "use the compiled or OpenMM coupled engine.")
        return "numpy", {"sim": simulation}
    if hasattr(simulation, "checkpoint_state"):
        return simulation.engine_name, simulation.checkpoint_state()
    raise CheckpointError(f"{type(simulation).__name__} does not support exact checkpoints.")


def save(simulation, path, *, note=None):
    """Write an exact checkpoint of ``simulation`` to ``path`` and return its header.

    The file is written under a temporary name and renamed, so an interrupted
    write never leaves a damaged checkpoint under ``path``. Saving reads the
    state only; the run continues unchanged.
    """
    engine, state = _engine_and_state(simulation)
    sim = state["sim"]
    payload = pickle.dumps(state, protocol=4)
    header = {"format": 1, "engine": engine, "step": int(sim.step_count), "time": float(sim.time),
              "dt": float(sim.dt), "model": str(sim.config.get("name", "")),
              "source_sha256": source_hash(), "config_sha256": config_hash(sim.config),
              "environment": environment(engine), "state_sha256": hashlib.sha256(payload).hexdigest(),
              "state_bytes": len(payload), "written_unix": time.time()}
    if hasattr(simulation, "reaction_interval"):
        header["reaction_interval"] = int(simulation.reaction_interval)
    if note:
        header["note"] = str(note)
    encoded = json.dumps(header, sort_keys=True).encode()
    path = Path(path)
    scratch = path.with_name(path.name + f".writing-{os.getpid()}")
    with open(scratch, "wb") as handle:
        handle.write(MAGIC)
        handle.write(struct.pack(">Q", len(encoded)))
        handle.write(encoded)
        handle.write(payload)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(scratch, path)
    return header


def _read(path):
    with open(path, "rb") as handle:
        if handle.read(len(MAGIC)) != MAGIC:
            raise CheckpointError(f"{path} is not a Chromatin Studio checkpoint (or is a newer format).")
        raw = handle.read(8)
        if len(raw) != 8:
            raise CheckpointError(f"{path} is truncated.")
        (size,) = struct.unpack(">Q", raw)
        if size > 1 << 20:
            raise CheckpointError(f"{path} has an implausible header.")
        try:
            header = json.loads(handle.read(size).decode())
        except ValueError as error:
            raise CheckpointError(f"{path} has an unreadable header.") from error
        return header, handle.read()


def read_header(path):
    """The header of a checkpoint, without loading its state."""
    return _read(path)[0]


def differences(header):
    """What differs between a checkpoint's recorded source/libraries and the present ones."""
    found = []
    if header.get("source_sha256") != source_hash():
        found.append("the simulation source code changed")
    now = environment(header.get("engine"))
    for key, value in header.get("environment", {}).items():
        if now.get(key) != value:
            found.append(f"{key}: checkpoint {value}, now {now.get(key)}")
    return found


def load(path, *, allow_changed=False, **options):
    """Restore the simulation stored at ``path``.

    Raises CheckpointMismatch when the source code or libraries differ from
    those that wrote the file; with ``allow_changed=True`` the run is restored
    anyway and ``simulation.checkpoint_differences`` lists what differs (the
    continuation is then not the identical run). ``options`` go to the engine
    (for the OpenMM coupled engine: ``device_index``, ``threads``).
    """
    header, payload = _read(path)
    if header.get("format") != 1:
        raise CheckpointError(f"{path}: unsupported checkpoint format {header.get('format')}.")
    if len(payload) != header.get("state_bytes") or hashlib.sha256(payload).hexdigest() != header.get("state_sha256"):
        raise CheckpointError(f"{path} is damaged: the stored state does not match its recorded hash.")
    changed = differences(header)
    if changed and not allow_changed:
        raise CheckpointMismatch(f"{path} cannot be continued exactly: " + "; ".join(changed)
                                 + ". Pass allow_changed=True (--allow-changed) to continue anyway.")
    state = _Unpickler(io.BytesIO(payload)).load()
    engine = header["engine"]
    if engine == "numpy":
        simulation = state["sim"]
    elif engine == "compiled":
        from .compiled import CompiledSimulation

        simulation = CompiledSimulation.from_checkpoint_state(state, **options)
    elif engine == "openmm-coupled":
        from .openmm_coupled import CoupledSimulation

        simulation = CoupledSimulation.from_checkpoint_state(state, **options)
    else:
        raise CheckpointError(f"{path}: unknown engine {engine!r}.")
    reference = getattr(simulation, "reference", simulation)
    if config_hash(reference.config) != header.get("config_sha256"):
        raise CheckpointError(f"{path} is damaged: its configuration does not match its recorded hash.")
    reference.checkpoint_differences = changed
    return simulation
