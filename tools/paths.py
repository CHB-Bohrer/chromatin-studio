#!/usr/bin/env python
"""Show and check this machine's folder locations (local_paths.yaml at the repository root).

  python tools/paths.py --check      print every location and whether it exists;
                                     exit 1 if a required one is missing or the file is invalid
  python tools/paths.py --get KEY    print one location (exit 1 if not set)
  python tools/paths.py --sh         print `export NAME=...` lines for bash scripts:
                                     eval "$(python tools/paths.py --sh)"

To relocate a Dropbox folder: edit local_paths.yaml, then run --check.
Needs only the standard library.
"""
import argparse
import shlex
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from chromatin_studio import local_paths  # noqa: E402

# Environment names the bash run scripts read, and the key each comes from.
SHELL_NAMES = {"CLOCK_DATA": "clock_data", "CLOCK_LOCAL": "local_scratch", "CONDA_ENV": "conda_env",
               "RUNS_DIR": "runs_dir", "RESULTS_DIR": "results_dir", "TUTORIAL_ENV": "tutorial_env"}


def run_check():
    path = local_paths.settings_file()
    print(f"Settings: {path}")
    try:
        paths = local_paths.load(path)
    except local_paths.PathsError as error:
        print(f"ERROR: {error}")
        return 1
    rows = local_paths.check(paths)
    width = max(len(k) for k, *_ in rows)
    missing = []
    for key, value, exists, required in rows:
        state = "ok" if exists else ("MISSING (required)" if required else "missing")
        note = local_paths.DESCRIPTIONS.get(key, "")
        print(f"  {key:<{width}}  {state:<18}  {value}" + (f"   # {note}" if note else ""))
        if required and not exists:
            missing.append(key)
    absent = [k for k in local_paths.REQUIRED if k not in paths]
    for key in absent:
        print(f"  {key:<{width}}  NOT SET (required)")
    if missing or absent:
        print(f"FAILED: required location(s) missing: {', '.join(missing + absent)}")
        return 1
    print("All required locations exist.")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true")
    group.add_argument("--get", metavar="KEY")
    group.add_argument("--sh", action="store_true")
    args = parser.parse_args(argv)
    if args.check:
        return run_check()
    try:
        paths = local_paths.load()
    except local_paths.PathsError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    if args.get:
        if args.get not in paths:
            print(f"ERROR: {args.get} is not set in {local_paths.settings_file()}", file=sys.stderr)
            return 1
        print(paths[args.get])
        return 0
    for name, key in SHELL_NAMES.items():
        if key in paths:
            print(f"export {name}={shlex.quote(paths[key].as_posix())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
