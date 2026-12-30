"""Which process holds which replica of a checkpoint folder. Read-only; safe beside a running set.

    python tools/calibration/sox2-locus/who_runs.py <checkpoint_dir or whole-sphere folder> [...]

A replica that is being run has a claim file ``<stem>.lock`` next to its checkpoint (process id, machine,
time of the claim; renewed at every checkpoint save, see ``sox2_locus.claim_replica``). This lists the
claims: the process id to stop, whether that process exists on this machine, and when the claim was last
renewed. Stopping the runner does not stop its worker processes; the ids printed here are the workers'.
Nothing is opened but the claim files, which are a few bytes and are never written while being read by
the jobs that matter (a claim is created once and afterwards only its time stamp changes).
"""
import argparse
import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from chromatin_studio.components import sox2_locus as study  # noqa: E402


def claims(folder):
    """One row per claim file of ``folder``: stem, pid, host, claimed, minutes since renewed, alive."""
    rows = []
    for path in sorted(Path(folder).glob("*.lock")):
        try:
            record, age = json.loads(path.read_text(encoding="utf-8")), time.time() - path.stat().st_mtime
        except (OSError, ValueError):
            continue                       # being created or removed at this moment
        here = record.get("host") == study.socket.gethostname()
        rows.append({"stem": path.name[:-len(".lock")], "pid": record.get("pid"), "host": record.get("host"),
                     "claimed_utc": record.get("claimed_utc"), "minutes_since_renewed": age / 60.0,
                     "alive": study._process_alive(record.get("pid")) if here else None})
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folders", nargs="+")
    args = parser.parse_args(argv)
    total = 0
    for folder in args.folders:
        rows = claims(folder)
        total += len(rows)
        print(f"{folder}: {len(rows)} replica(s) claimed" + ("" if rows else " (nothing is running here, or it ended cleanly)"))
        for row in rows:
            state = {True: "running", False: "NOT running (left by a killed job; the next start replaces it)",
                     None: f"on another machine ({row['host']})"}[row["alive"]]
            print(f"  {row['stem']:<34} process {row['pid']:<8} {state}; claimed {row['claimed_utc']}, "
                  f"renewed {row['minutes_since_renewed']:.0f} min ago")
    return total


if __name__ == "__main__":
    main()
