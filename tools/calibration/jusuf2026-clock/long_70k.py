#!/usr/bin/env python
"""Continue the saved 70,000-bead trajectories in chunks, one GPU process at a time, safely restartable.

The long run for the 150 kb clock (owner's go-ahead 2026-12-26). It only orchestrates: every chunk is one call of
``run_70k.py --mode prodcont``, the runner that made the saved segments, from the same frozen source and model, so
the continuation is the same simulation. A chunk continues a trajectory from the last whole frame of its newest
segment and writes a new segment folder (``...-contN``) beside it.

Restart: run the same command again. Each frame is on disk as soon as it is written, so an interruption loses less
than one frame interval; the next call continues from the last whole frame with a new noise seed (recorded in the
segment's manifest), which is a statistically equivalent continuation, not a bit-identical one.

The card is protected as in the other long GPU jobs (``tools/calibration/gpu_guard.py``): the driver holds the
one-GPU-job lock for the whole run and reads nvidia-smi once a minute. Above ``--max-temp`` it ends the running chunk
(nothing written is lost), waits until the card is back at ``--resume-temp`` and goes on in a new segment. It stops
for good if the memory clock is above ``--max-mem-clock`` (the cap resets on reboot and needs an admin shell).

After a crash of the PC the coordinate file of the segment that was being written can end in a torn frame or in
frames the file system filled with zeros. The frozen runner cannot start from the first and would start from the
second as if it were a configuration. Before every chunk the driver therefore looks at the end of the newest segment:
a torn frame and trailing frames that hold a bead at exactly (0, 0, 0) are moved into a side file
(``coords.f32.removed-tail-<time>``; nothing is deleted) and the run continues from the last sound frame. Non-finite
values, or more unsound frames than ``--tail-frames``, stop the run (exit code 6): that is not a crash signature and
needs a look. ``--dry-run`` reports the same findings for every part and changes nothing.

Stop cleanly: create a file named ``STOP-long-run`` in the root folder; the driver ends before the next chunk.
To stop inside a chunk, end the runner process; nothing already written is lost.

    python tools/calibration/jusuf2026-clock/long_70k.py --dry-run        # plan, disk needed, nothing started
    python tools/calibration/jusuf2026-clock/long_70k.py --gpu 0          # run to the default target

Folders default to this machine's ``local_paths.yaml`` (``local_scratch``/70k for the trajectories, ``clock_data`` for
the frozen source, model and runner). The driver itself needs only the standard library.
"""
import argparse
import array
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import gpu_guard  # noqa: E402  (tools/calibration/gpu_guard.py)
from gpu_guard import query_gpu  # noqa: E402

STOP_FILE = "STOP-long-run"


def whole_frames(folder, beads):
    path = Path(folder) / "coords.f32"
    return path.stat().st_size // (beads * 3 * 4) if path.exists() else 0


def read_manifest(folder):
    try:
        with open(Path(folder) / "manifest.json", encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return None


def frame_fault(data, beads):
    """Why these bytes are not one configuration of the chain, or None: 'non-finite', or 'zeros' (a bead at exactly 0, 0, 0)."""
    values = array.array("f")
    values.frombytes(data)
    if sys.byteorder != "little":
        values.byteswap()
    if not all(map(math.isfinite, values)):
        return "non-finite"
    x, y, z = values[0::3], values[1::3], values[2::3]
    if any(x[i] == 0.0 and y[i] == 0.0 and z[i] == 0.0 for i in range(beads)):
        return "zeros"                       # never written: what a file system leaves at the end of a file after a crash
    return None


def tail_state(folder, beads, look=20):
    """End of a segment's coordinate file: whole frames, torn bytes after them, unsound trailing frames and what is wrong with them."""
    path, frame = Path(folder) / "coords.f32", beads * 3 * 4
    size = path.stat().st_size if path.exists() else 0
    whole = size // frame
    state = {"whole": whole, "torn_bytes": size - whole * frame, "unsound": 0, "fault": None, "all_looked_at_unsound": False}
    with open(path, "rb") if whole else open(os.devnull, "rb") as handle:
        for back in range(min(whole, look)):
            handle.seek((whole - 1 - back) * frame)
            fault = frame_fault(handle.read(frame), beads)
            if fault is None:
                break
            state["unsound"] += 1
            state["fault"] = "non-finite" if "non-finite" in (fault, state["fault"]) else fault
        else:
            state["all_looked_at_unsound"] = whole > 0
    return state


def describe_tail(state):
    found = []
    if state["torn_bytes"]:
        found.append(f"a torn frame of {state['torn_bytes']:,} bytes at the end")
    if state["unsound"]:
        found.append(f"{state['unsound']} trailing frame(s) with {'non-finite values' if state['fault'] == 'non-finite' else 'beads at exactly zero'}")
    return " and ".join(found)


def mend_tail(root, folder, beads, look=20):
    """Make the newest segment end in a sound frame. Returns 'sound', 'mended' or 'fault' (left as it is)."""
    state = tail_state(folder, beads, look)
    if not state["torn_bytes"] and not state["unsound"]:
        return "sound"
    if state["fault"] == "non-finite" or (state["all_looked_at_unsound"] and state["whole"] > look):
        log(root, f"{Path(folder).name}: {describe_tail(state)}. This is not what a crash leaves; nothing was changed.")
        return "fault"
    path, keep = Path(folder) / "coords.f32", (state["whole"] - state["unsound"]) * beads * 3 * 4
    side = path.with_name(f"coords.f32.removed-tail-{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}")
    with open(path, "rb") as source:
        source.seek(keep)
        side.write_bytes(source.read())
    with open(path, "r+b") as handle:
        handle.truncate(keep)
    log(root, f"{Path(folder).name}: {describe_tail(state)}, as after a crash of the PC; moved into {side.name}. "
              f"The segment now ends at whole frame {keep // (beads * 3 * 4)}.")
    return "mended"


def usable(folder):
    """A segment a continuation can start from: a production manifest and at least one whole frame."""
    manifest = read_manifest(folder)
    if not manifest or "burn_in" not in manifest or "production_start_time" not in manifest:
        return None
    frames = whole_frames(folder, int(manifest["beads"]))
    return (manifest, frames) if frames >= 1 else None


def last_time(manifest, frames):
    """Time of a segment's last whole frame, by the rule of run_70k.py (a continuation does not repeat its start frame)."""
    start = manifest.get("segment_start_time", manifest["production_start_time"])
    return start + (frames - 1 + (1 if manifest.get("segment") else 0)) * manifest["frame_interval_reduced"]


def trajectory(root, seed, dt):
    """Segments of one trajectory: every folder found, the newest usable one, and the chain of parts that leads to it."""
    base = Path(root) / f"traj-dt{dt:g}-seed{seed}"
    found = [(0, base)] if base.exists() else []
    pattern = re.compile(re.escape(base.name) + r"-cont(\d+)$")
    for entry in sorted(Path(root).iterdir()) if Path(root).exists() else []:
        match = pattern.match(entry.name)
        if match and entry.is_dir():
            found.append((int(match.group(1)), entry))
    found.sort()
    state = {number: usable(folder) for number, folder in found}
    good = [(number, folder) for number, folder in found if state[number]]
    if not good:
        return {"base": base, "found": found, "latest": None, "parts": [], "done_units": 0.0, "next_index": 1, "notes": []}
    number, latest = good[-1]
    manifest, frames = state[number]
    done = last_time(manifest, frames) - manifest["production_start_time"]
    # the parts in run order: follow "continued_from" back from the newest usable segment
    by_name = {folder.name: (n, folder) for n, folder in found}
    parts, notes, at = [latest], [], manifest
    while at.get("continued_from"):
        name = Path(str(at["continued_from"]).replace("\\", "/")).name
        if name not in by_name:
            notes.append(f"segment {name}, which {parts[0].name} continues, is not in this folder")
            break
        parts.insert(0, by_name[name][1])
        at = read_manifest(parts[0]) or {}
    off_chain = [folder.name for _, folder in good if folder not in parts]
    if off_chain:
        notes.append("usable segments that are not part of the newest chain (leave them out of the analysis): " + ", ".join(off_chain))
    empty = [folder.name for n, folder in found if not state[n]]
    if empty:
        notes.append("segments without a whole frame or a production manifest (skipped): " + ", ".join(empty))
    return {"base": base, "found": found, "latest": latest, "parts": parts, "done_units": float(done), "manifest": manifest,
            "frames_latest": int(frames), "next_index": max(n for n, _ in found) + 1, "notes": notes}


def log(root, text):
    line = f"{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')} {text}"
    print(line, flush=True)
    with open(Path(root) / "long-run.log", "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def defaults():
    """Folders from local_paths.yaml, if this checkout has one; every one can be given on the command line instead."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    try:
        from chromatin_studio import local_paths
        scratch, clock = local_paths.get("local_scratch"), local_paths.get("clock_data")
    except Exception:
        return {}
    out = {}
    if scratch:
        out["root"] = str(Path(scratch) / "70k")
    if clock:
        out.update(src=str(Path(clock) / "src-228a5ba"), model=str(Path(clock) / "model-70k-bare.json"),
                   runner=str(Path(clock) / "tools" / "run_70k.py"))
    return out


def main(argv=None):
    known = defaults()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=known.get("root"), help="folder that holds traj-dt<dt>-seed<N>[-contK]; new segments are written here")
    parser.add_argument("--src", default=known.get("src"), help="frozen source the saved segments were made with")
    parser.add_argument("--model", default=known.get("model"), help="model file of the saved segments")
    parser.add_argument("--runner", default=known.get("runner"), help="run_70k.py to call")
    parser.add_argument("--seeds", default="1,2")
    parser.add_argument("--dt", type=float, default=0.004)
    parser.add_argument("--target-units", type=float, default=1_000_000, help="production time units per trajectory, counted from the end of burn-in")
    parser.add_argument("--chunk-units", type=float, default=250_000, help="units per segment; the trajectories take turns")
    parser.add_argument("--gpu", default=None, help="device index as nvidia-smi shows it; sets CUDA_DEVICE_ORDER=PCI_BUS_ID and CUDA_VISIBLE_DEVICES")
    parser.add_argument("--max-restarts", type=int, default=3, help="failed chunks tolerated in this call before it gives up")
    parser.add_argument("--min-free-gb", type=float, default=5.0, help="disk space that must remain after the frames still to write")
    parser.add_argument("--max-temp", type=float, default=80.0, help="end the running chunk at this GPU temperature (C) and wait")
    parser.add_argument("--resume-temp", type=float, default=70.0)
    parser.add_argument("--max-mem-clock", type=float, default=9501.0, help="stop if the GPU memory clock (MHz) is above this")
    parser.add_argument("--poll-s", type=float, default=60.0, help="seconds between looks at nvidia-smi")
    parser.add_argument("--tail-frames", type=int, default=20, help="unsound frames at the end of a segment that are still taken for the trace of a crash")
    parser.add_argument("--lock-file", default=None, help="one-GPU-job lock; default: the lock of the other long GPU jobs")
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)
    for name in ("root", "src", "model", "runner"):
        if not getattr(args, name):
            parser.error(f"--{name} is not set and local_paths.yaml does not give it")
    root = Path(args.root)
    seeds = [int(s) for s in args.seeds.split(",")]

    def survey():
        return {seed: trajectory(root, seed, args.dt) for seed in seeds}

    state = survey()
    missing = [seed for seed in seeds if state[seed]["latest"] is None]
    if missing:
        print(f"No usable production segment for seed(s) {missing} under {root}: this driver only continues saved trajectories.")
        return 2
    to_write = 0
    for seed in seeds:
        t = state[seed]
        manifest = t["manifest"]
        remaining = max(0.0, args.target_units - t["done_units"])
        size = remaining / manifest["frame_interval_reduced"] * int(manifest["beads"]) * 12
        to_write += size
        print(f"seed {seed}: {t['done_units']:,.0f} of {args.target_units:,.0f} production units done; newest segment {t['latest'].name} "
              f"({t['frames_latest']} whole frames); still to write {size / 1e9:.1f} GB")
        print(f"  parts for the analysis, in order: {','.join(str(p) for p in t['parts'])}")
        for note in t["notes"]:
            print(f"  note: {note}")
        for part in t["parts"]:
            found = describe_tail(tail_state(part, int(manifest["beads"]), args.tail_frames))
            if found:
                print(f"  note: {part.name} has {found}" + (" (the run mends this before it continues; leave these frames out of an analysis made before that)"
                                                             if part == t["latest"] else " (it was continued from as it is: check this part before using what follows it)"))
    free = shutil.disk_usage(root).free
    print(f"disk: {to_write / 1e9:.1f} GB to write, {free / 1e9:.1f} GB free under {root}")
    if to_write + args.min_free_gb * 1e9 > free:
        print(f"Not started: that would leave less than {args.min_free_gb:g} GB free. Free space or lower --target-units.")
        return 3
    if args.dry_run:
        print("dry run: nothing started")
        return 0

    env = dict(os.environ)
    if args.gpu is not None:
        env.update(CUDA_DEVICE_ORDER="PCI_BUS_ID", CUDA_VISIBLE_DEVICES=str(args.gpu))
    smi = "0" if args.gpu is None else str(args.gpu)
    guard = gpu_guard.GpuGuard(duty=1.0, max_temp=args.max_temp, resume_temp=args.resume_temp, max_mem_clock=args.max_mem_clock,
                               log=lambda text: log(root, text))
    guard.gpu = smi
    guard.lock_path = args.lock_file or (gpu_guard.LOCK_PATH if smi == "0" else gpu_guard.LOCK_PATH.replace(".lock", f"-gpu{smi}.lock"))
    try:
        with guard:
            return drive(args, root, seeds, env, smi)
    except gpu_guard.GpuBusy as error:
        print(f"Not started: {error}")
        return 5


def watch(process, args, root, smi):
    """Wait for a chunk; end it if the card is too hot or its memory clock is too high. Returns (exit code, reason)."""
    hottest = 0.0
    while True:
        try:
            return process.wait(timeout=args.poll_s), None, hottest
        except subprocess.TimeoutExpired:
            pass
        reading = query_gpu(smi)
        if reading is None:
            continue
        temperature, _, mem_clock = reading
        hottest = max(hottest, temperature)
        reason = ("memory clock" if mem_clock > args.max_mem_clock else "hot" if temperature >= args.max_temp else None)
        if reason:
            process.terminate()
            process.wait()
            log(root, f"chunk ended by the driver: {temperature:.0f} C, memory clock {mem_clock:.0f} MHz ({reason})")
            return None, reason, hottest


def drive(args, root, seeds, env, smi):
    failures = 0
    log(root, f"long run: target {args.target_units:,.0f} production units, chunks of {args.chunk_units:,.0f}, seeds {seeds}, gpu {args.gpu}")
    while True:
        state = {seed: trajectory(root, seed, args.dt) for seed in seeds}
        behind = [seed for seed in seeds if state[seed]["done_units"] < args.target_units - 1e-6]
        if not behind:
            log(root, "target reached for every trajectory")
            for seed in seeds:
                log(root, f"seed {seed} parts: {','.join(str(p) for p in state[seed]['parts'])}")
            return 0
        if (root / STOP_FILE).exists():
            log(root, f"stopped: {STOP_FILE} is present (remove it and run the same command to go on)")
            return 0
        reading = query_gpu(smi)
        if reading is not None and reading[2] > args.max_mem_clock:
            log(root, f"stopped: GPU memory clock {reading[2]:.0f} MHz is above {args.max_mem_clock:.0f}; set the cap in an admin shell "
                      "(nvidia-smi -lmc 405,9501; it resets on reboot) and run the same command again")
            return 4
        mended = [mend_tail(root, state[s]["latest"], int(state[s]["manifest"]["beads"]), args.tail_frames) for s in behind]
        if "fault" in mended:
            log(root, "stopped: a segment does not end in a sound frame and this is not the trace of a crash (see the line above); "
                      "nothing continues from it until someone has looked")
            return 6
        if "mended" in mended:
            continue                                                         # read the segments again: frames and times have changed
        seed = min(behind, key=lambda s: state[s]["done_units"])          # the trajectory that is furthest behind goes next
        t = state[seed]
        frame = t["manifest"]["frame_interval_reduced"]
        goal = min(args.target_units, (int(t["done_units"] // args.chunk_units) + 1) * args.chunk_units)
        if goal - t["done_units"] < max(frame, 0.1 * args.chunk_units):   # a sliver left before the chunk boundary: take the next chunk with it
            goal = min(args.target_units, goal + args.chunk_units)
        output = root / f"{t['base'].name}-cont{t['next_index']}"
        command = [args.python, str(args.runner), "--src", str(args.src), "--model", str(args.model), "--seed", str(seed),
                   "--dt", repr(args.dt), "--mode", "prodcont", "--frame-units", repr(float(frame)), "--prod-units", repr(float(goal)),
                   "--continue-from", str(t["latest"]), "--output", str(output)]
        log(root, f"seed {seed}: {t['done_units']:,.0f} -> {goal:,.0f} units, from {t['latest'].name} into {output.name}")
        started = time.monotonic()
        with open(root / f"{output.name}.log", "w", encoding="utf-8") as out:
            process = subprocess.Popen(command, stdout=out, stderr=subprocess.STDOUT, env=env)
            code, reason, hottest = watch(process, args, root, smi)
        after = trajectory(root, seed, args.dt)
        manifest = read_manifest(output) or {}
        log(root, f"seed {seed}: {output.name} ended with exit code {code}, status {manifest.get('status')}, now {after['done_units']:,.0f} units, "
                  f"{manifest.get('steps_per_second') or 0:,.0f} steps/s, {(time.monotonic() - started) / 3600:.2f} h, hottest {hottest:.0f} C")
        if reason == "memory clock":
            log(root, "stopped: set the memory-clock cap in an admin shell (nvidia-smi -lmc 405,9501) and run the same command again")
            return 4
        if reason == "hot":
            waited = time.monotonic()
            while time.monotonic() - waited < 1800:
                time.sleep(min(args.poll_s, 15))
                reading = query_gpu(smi)
                if reading is None or reading[0] <= args.resume_temp:
                    break
            log(root, f"card back at {reading[0] if reading else float('nan'):.0f} C after {(time.monotonic() - waited) / 60:.1f} min; going on")
            continue
        if code != 0:
            failures += 1
            if failures > args.max_restarts:
                log(root, f"giving up after {failures} failed chunks; see {output.name}.log. Running the same command again continues from the last whole frame.")
                return 1
            time.sleep(30)


if __name__ == "__main__":
    sys.exit(main())
