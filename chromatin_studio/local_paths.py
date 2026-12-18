"""Machine-specific folder locations, read from ``local_paths.yaml`` at the repository root.

Every location outside the repository (Dropbox run data, documents, the lab notebook,
local GPU scratch, the tutorial voice environment) is configured in that one file, which
is gitignored. ``local_paths.example.yaml`` is the committed template. To relocate a
folder, edit ``local_paths.yaml`` and run ``python tools/paths.py --check``.

The file is a flat ``key: value`` mapping. A value may refer to another key as
``${key}``, so the project folders follow ``project_dropbox`` and moving the project
means changing one line. Keys left out fall back to ``DEFAULTS`` below. The parser
needs no third-party package, so the simulator keeps its numpy/scipy-only install.

Set ``CHROMATIN_LOCAL_PATHS`` to read a different settings file (the tests do this).
"""
from __future__ import annotations

import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = ROOT / "local_paths.yaml"
EXAMPLE = ROOT / "local_paths.example.yaml"
ENV_VAR = "CHROMATIN_LOCAL_PATHS"

# Folder layout inside project_dropbox. Used for any key the settings file leaves out.
DEFAULTS = {
    "data_dir": "${project_dropbox}/data",
    "results_dir": "${project_dropbox}/results_raw",
    "documents_dir": "${project_dropbox}/documents",
    "runs_dir": "${results_dir}/chromatin-runs",
    "clock_data": "${runs_dir}/1kb-clock",
}

# Keys every machine needs, in report order, with what they hold. A missing folder
# for a key in REQUIRED makes ``--check`` fail.
DESCRIPTIONS = {
    "dropbox_root": "Dropbox folder",
    "project_dropbox": "this project's Dropbox folder",
    "data_dir": "inputs and large datasets",
    "results_dir": "run outputs, scans, caches",
    "documents_dir": "paper, design doc PDF, tutorials, notes",
    "lab_notebook_dir": "lab notebook for this project",
    "runs_dir": "calibration and component-study runs",
    "clock_data": "1 kb clock runs (CLOCK_DATA of the queue scripts)",
    "evidence_dir": "component-study reports for the Evidence view",
    "local_scratch": "local, non-synced scratch for long GPU runs (CLOCK_LOCAL)",
    "tutorial_env": "tutorial render and narration environments, voice models",
    "conda_env": "conda environment the GPU run scripts put on PATH",
}
REQUIRED = ("dropbox_root", "results_dir", "lab_notebook_dir", "runs_dir")

_REF = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}")


class PathsError(RuntimeError):
    """The settings file is missing, malformed or refers to an unknown key."""


def settings_file() -> Path:
    override = os.environ.get(ENV_VAR)
    return Path(override).expanduser() if override else SETTINGS


def parse(text: str) -> dict:
    """Read a flat ``key: value`` YAML mapping (comments, blank lines, optional quotes)."""
    raw = {}
    for number, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        key, sep, value = stripped.partition(":")
        key = key.strip()
        if not sep or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", key):
            raise PathsError(f"line {number}: expected 'key: value', got {line!r}")
        value = value.strip()
        if value[:1] in ("'", '"'):
            quote = value[0]
            end = value.find(quote, 1)
            if end < 0:
                raise PathsError(f"line {number}: unclosed quote")
            value = value[1:end]
        else:
            value = re.split(r"\s+#", value, maxsplit=1)[0].strip()
        if key in raw:
            raise PathsError(f"line {number}: {key} is set twice")
        raw[key] = value
    return raw


def resolve(raw: dict) -> dict:
    """Expand ``${key}`` references and ``~``; return absolute Paths (empty values are dropped)."""
    merged = {**DEFAULTS, **{k: v for k, v in raw.items() if v != ""}}
    out = {}

    def expand(key, stack=()):
        if key in out:
            return out[key]
        if key in stack:
            raise PathsError("circular reference: " + " -> ".join(stack + (key,)))
        if key not in merged:
            raise PathsError(f"{stack[-1] if stack else key} refers to ${{{key}}}, which is not set")
        value = _REF.sub(lambda m: str(expand(m.group(1), stack + (key,))), merged[key])
        out[key] = Path(os.path.expanduser(value))
        return out[key]

    for key in merged:
        try:
            expand(key)
        except PathsError:
            if key in DEFAULTS and key not in raw:
                continue        # a default whose base key is not configured on this machine
            raise
    return out


def load(path: Path | None = None) -> dict:
    """All configured locations as Paths. Raises PathsError if the file is missing or invalid."""
    path = path or settings_file()
    if not path.is_file():
        raise PathsError(f"{path} not found. Copy {EXAMPLE.name} to {SETTINGS.name} and set this machine's folders.")
    return resolve(parse(path.read_text(encoding="utf-8")))


def get(key: str, default=None):
    """One location, or ``default`` if the settings file or the key is absent."""
    try:
        return load().get(key, default)
    except PathsError:
        return default


def check(paths: dict) -> list[tuple[str, Path, bool, bool]]:
    """(key, path, exists, required) for every configured location, in report order."""
    order = [k for k in DESCRIPTIONS if k in paths] + sorted(k for k in paths if k not in DESCRIPTIONS)
    return [(k, paths[k], paths[k].exists(), k in REQUIRED) for k in order]
