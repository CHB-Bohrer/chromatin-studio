"""Read the relaxation of the label pairs from a ``sox2_locus`` run that is still going.

    python relaxation_peek.py <output folder of the run>
    python relaxation_peek.py --tracks <checkpoint_dir of the run>

Read-only, one process: it imports nothing from the repository (and in its first form only
the standard library; ``--tracks`` also needs numpy, which a machine that runs the study has), so
it can be run from a copy of this one file next to jobs that were started from an older
checkout. It reads ``raw/<case>-r<N>.json`` and ``raw/<case>-r<N>.partial.json`` (the
runner writes a partial file every ``partial_every`` samples once the burn-in is over) and
writes nothing.

On Windows a file that another program holds open cannot be replaced, and the running job
replaces its partial file. The files are therefore opened with full sharing (read, write
and delete), so a read here cannot make the job's next save fail.

What it prints, per case, over the replicas that have samples:

    C(lag) = 1 - MSD(lag) / (2 <d^2>)

the autocorrelation of the pairs' separation vector (no mean removed) at the recorded lags,
for the three pairs 120 to 125 kb apart together and for the 14 kb pair, and the lag where
it falls to 1/e, interpolated in log(lag). This is the quantity that
``chromatin_studio.components.sox2_grade`` hands to the research-grade standard for run
files without stored vectors (tested to give the same number). The time counts as resolved
only when every replica has sampled at least 10 of them.

``--tracks`` reads the replicas' sums files in the checkpoint folder instead
(``sox2_locus-<case>-seed<N>.sums.npz``, and the ``.sums.burn<steps>.npz`` files that a
continuation with a longer burn-in sets aside). They hold the separation vector of every
pair at every sample, so the autocorrelation is known at every lag up to half the sampled
time, not only up to the largest recorded lag. The estimator is the standard's
(``chromatin_studio.sampling.vector_relaxation``: unbiased in the lag, no mean removed, 1/e
by linear interpolation; tested to give the same number).

Everything printed is an in-progress reading of unfinished runs: PRELIMINARY, for sizing
the rest of the run, not a result.
"""

import json
import math
import sys
from pathlib import Path

LONG_PAIRS = ("alexander_sox2_scr", "alexander_control", "alexander_scr_control")     # 120 to 125 kb apart
SHORT_PAIR = ("alexander_short",)                                                     # 14 kb apart
PAIR_ORDER = ("alexander_sox2_scr", "alexander_control", "alexander_scr_control", "alexander_short",
              "platania_sox2_scr")                 # order of the pairs in a sums file (the study's PAIRS)
RESOLVED_TAU = 10.0                                # chromatin_studio.sampling.RESOLVED_TAU
SECONDS_PER_UNIT = 3.40e-3                         # KB1_CLOCK (needs review): for the seconds in brackets only


def read_shared(path):
    """The file's bytes, opened so that another process may still replace or delete it."""
    if sys.platform != "win32":
        return Path(path).read_bytes()
    import ctypes
    import msvcrt
    import os
    from ctypes import wintypes
    create = ctypes.WinDLL("kernel32", use_last_error=True).CreateFileW
    create.argtypes = [wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, wintypes.LPVOID, wintypes.DWORD,
                       wintypes.DWORD, wintypes.HANDLE]
    create.restype = wintypes.HANDLE
    generic_read, share_all, open_existing, normal = 0x80000000, 0x1 | 0x2 | 0x4, 3, 0x80
    handle = create(str(path), generic_read, share_all, None, open_existing, normal, None)
    if handle == wintypes.HANDLE(-1).value:
        raise ctypes.WinError(ctypes.get_last_error())
    with os.fdopen(msvcrt.open_osfhandle(handle, os.O_RDONLY), "rb") as stream:
        return stream.read()


def load(output):
    """Observables per case from the finished and partial files of a run folder."""
    raw = Path(output) / "raw"
    if not raw.is_dir():
        raise SystemExit(f"No raw/ folder in {output}.")
    names = sorted(p.name for p in raw.glob("*.json"))
    cases, skipped = {}, []
    for name in names:
        if name.endswith(".failed.json") or name.endswith(".tmp"):
            continue
        if name.endswith(".partial.json") and name.replace(".partial.json", ".json") in names:
            continue
        try:
            record = json.loads(read_shared(raw / name).decode("utf-8"))
        except (OSError, ValueError) as error:          # being replaced at this moment, or not there any more
            skipped.append(f"{name}: {error}")
            continue
        observables = dict(record["observables"], _file=name, _complete=bool(record.get("complete")),
                           _replica=record.get("replica"))
        cases.setdefault(record["case"]["id"], []).append(observables)
    return cases, skipped


def pair_square(record, pair):
    """Mean square distance of one pair in one replica: from its series, else from its distance histogram."""
    series = record.get("series")
    key = f"d2_{pair}"
    if series and key in series["names"] and series["values"]:
        column = series["names"].index(key)
        return sum(row[column] for row in series["values"]) / len(series["values"])
    counts = (record.get("hist3") or {}).get(pair) or []
    total = sum(counts)
    if not total:
        return None
    width = float(record["hist_width"])
    return sum(count * ((k + 0.5) * width) ** 2 for k, count in enumerate(counts)) / total


def correlation(records, pairs):
    """C at the lags every usable replica has, the 1/e lag and whether the runs resolve it; None without data."""
    usable = [r for r in records if r.get("samples") and r.get("msd") and r["msd"]["lag_units"]
              and all(p in r["msd"]["pairs"] for p in pairs) and all(pair_square(r, p) is not None for p in pairs)]
    if not usable:
        return None
    lags = min((r["msd"]["lag_units"] for r in usable), key=len)
    moved, square = [0.0] * len(lags), 0.0
    for record in usable:
        for pair in pairs:
            entry = record["msd"]["pairs"][pair]
            for k in range(len(lags)):
                moved[k] += entry["sum"][k] / entry["count"][k]
            square += pair_square(record, pair)
    values = [1.0 - m / (2.0 * square) for m in moved]
    duration = min(r["time_done"] - (r.get("burn_in_units") or 0.0) for r in usable)
    level, tau = math.exp(-1.0), None
    below = [k for k, value in enumerate(values) if value <= level]
    if below and below[0] > 0:
        k = below[0]
        fraction = (values[k - 1] - level) / (values[k - 1] - values[k])
        tau = math.exp(math.log(lags[k - 1]) + fraction * (math.log(lags[k]) - math.log(lags[k - 1])))
    elif below:
        tau = float(lags[0])                              # already below 1/e at the first lag: an upper bound
    return {"lags": list(lags), "correlation": values, "tau": tau, "duration": duration, "replicas": len(usable),
            "resolved": bool(tau is not None and duration >= RESOLVED_TAU * tau)}


def describe(found):
    if found is None:
        return ["    no samples yet"]
    lines = ["    lag (time units)   C(lag)"]
    lines += [f"    {lag:16.0f}   {value:6.3f}" for lag, value in zip(found["lags"], found["correlation"])]
    if found["tau"] is None:
        lines.append(f"    1/e not reached: C = {found['correlation'][-1]:.3f} at the largest lag, {found['lags'][-1]:.0f} "
                     f"units ({found['lags'][-1] * SECONDS_PER_UNIT:.0f} s). The relaxation time is longer than that.")
    else:
        state = "resolved" if found["resolved"] else (
            f"NOT resolved: the shortest replica has sampled {found['duration'] / found['tau']:.1f} of them, "
            f"{RESOLVED_TAU:g} are required")
        lines.append(f"    1/e time: {found['tau']:.0f} time units ({found['tau'] * SECONDS_PER_UNIT:.0f} s); {state}.")
        lines.append(f"    15 of them (burn-in 5, production 10): {15 * found['tau']:.0f} time units per replica.")
    return lines


def load_tracks(folder):
    """Per case and kind of file, each replica's vectors (samples, pairs, 3) and the time between samples."""
    import io
    import numpy as np
    found, skipped = {}, []
    for path in sorted(Path(folder).glob("sox2_locus-*.sums*.npz")):
        if ".next." in path.name or path.name.endswith(".tmp.npz"):
            continue
        try:
            with np.load(io.BytesIO(read_shared(path)), allow_pickle=False) as data:
                signature = json.loads(str(data["signature"]))
                tracks = np.asarray(data["tracks"], dtype=float)
        except (OSError, ValueError, KeyError) as error:
            skipped.append(f"{path.name}: {error}")
            continue
        case = signature["case"]
        dt = float(signature["params"]["dt"]) * (0.5 if case.endswith("_half_dt") else 1.0)
        kind = "current samples" if path.name.endswith(".sums.npz") else "set aside by a longer burn-in"
        found.setdefault((case, kind), []).append(
            {"file": path.name, "vectors": np.transpose(tracks, (1, 0, 2)), "interval": int(signature["every"]) * dt})
    return found, skipped


def track_relaxation(replicas, pairs):
    """The standard's estimate from stored vectors: C at every lag to half the series, its 1/e time, resolved."""
    import numpy as np
    usable = [r for r in replicas if len(r["vectors"]) >= 4]
    if not usable:
        return None
    columns = [PAIR_ORDER.index(pair) for pair in pairs]
    samples = min(len(r["vectors"]) for r in usable)
    interval = usable[0]["interval"]
    total = np.zeros(samples)
    size = 1 << int(math.ceil(math.log2(2 * samples)))
    for replica in usable:
        for column in columns:
            for axis in range(3):
                spectrum = np.fft.rfft(replica["vectors"][:samples, column, axis], size)
                total += np.fft.irfft(spectrum * np.conjugate(spectrum), size)[:samples] / (samples - np.arange(samples))
    acf = total / total[0]
    half = max(2, samples // 2)
    level, tau = math.exp(-1.0), None
    below = np.nonzero(acf[:half] <= level)[0]
    if below.size and below[0] > 0:
        k = int(below[0])
        tau = float((k - 1 + (acf[k - 1] - level) / (acf[k - 1] - acf[k])) * interval)
    duration = (samples - 1) * interval
    shown = sorted({int(round(k)) for k in np.geomspace(1, half - 1, 18)})
    return {"lags": [k * interval for k in shown], "correlation": [float(acf[k]) for k in shown], "tau": tau,
            "duration": duration, "replicas": len(usable),
            "resolved": bool(tau is not None and duration >= RESOLVED_TAU * tau)}


def main_tracks(folder):
    found, skipped = load_tracks(folder)
    print("PRELIMINARY in-progress reading of unfinished runs; for sizing the run, not a result.")
    if not found:
        print("No sums files in that folder.")
    for (case, kind), replicas in sorted(found.items()):
        print(f"\ncase {case}, {kind}: {len(replicas)} replica file(s)")
        for replica in replicas:
            count = len(replica["vectors"])
            print(f"  {replica['file']}: {count} samples, {count * replica['interval']:.0f} time units")
        for title, pairs in (("pairs 120 to 125 kb apart", LONG_PAIRS), ("pair 14 kb apart", SHORT_PAIR)):
            print(f"  {title}:")
            print("\n".join(describe(track_relaxation(replicas, pairs))))
    for line in skipped:
        print(f"skipped {line}")


def main(arguments):
    if len(arguments) == 2 and arguments[0] == "--tracks":
        return main_tracks(arguments[1])
    if len(arguments) != 1:
        raise SystemExit(__doc__)
    cases, skipped = load(arguments[0])
    print("PRELIMINARY in-progress reading of unfinished runs; for sizing the run, not a result.")
    if not cases:
        print("No finished or partial run files yet: the replicas are still in their burn-in "
              "(the first partial file appears partial_every samples after it).")
    for case, records in sorted(cases.items()):
        print(f"\ncase {case}: {len(records)} replica file(s)")
        for record in sorted(records, key=lambda r: r["_file"]):
            sampled = record["time_done"] - (record.get("burn_in_units") or 0.0)
            print(f"  {record['_file']}: {'finished' if record['_complete'] else 'in progress'}, "
                  f"{record.get('samples', 0)} samples, {sampled:.0f} time units sampled after "
                  f"{record.get('burn_in_units') or 0:.0f} of burn-in")
        for title, pairs in (("pairs 120 to 125 kb apart", LONG_PAIRS), ("pair 14 kb apart", SHORT_PAIR)):
            print(f"  {title}:")
            print("\n".join(describe(correlation(records, pairs))))
    for line in skipped:
        print(f"skipped {line}")


if __name__ == "__main__":
    main(sys.argv[1:])
