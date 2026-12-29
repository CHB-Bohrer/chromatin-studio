"""70,000-bead jusuf2026 bare chain (35 x 2 Mb units, source sphere) on the native OpenMM CUDA engine.

Modes
  dtcheck : fixed number of reduced units from the seed's initial fold; frames every --frame-units.
  burnprod: burn-in watched live, then production.
    Burn-in: every --check-units the mean <R^2(515)> over all 515-apart pairs at least
    1,000 beads from both chain ends is recorded (diag.jsonl). Burn-in ends when, over the
    last --plateau-window units, a straight-line fit changes by less than --plateau-tol of
    the mean (minimum --min-burn units), or when --max-burn units are reached (recorded as
    "budget reached, not levelled").
    Production: --prod-units units, float32 frames (all beads) every --frame-units units to
    coords.f32 (frames x beads x 3), frame 0 = first production state.
  fromstart: no burn-in inside the run. Frames are saved from the first state on (frame 0 = the start, time 0) for
    --prod-units units, so the approach to the stationary state is on disk and the analysis sets the burn-in.
    Continued by prodcont like any production. Meant for a run from a second kind of start (--start compact).
  prodcont: continue an interrupted production (--continue-from DIR, the previous segment).
    Starts from the last whole frame of DIR/coords.f32 (float32), with a new noise seed
    (seed + 1,000,003 x segment), and writes the frames that follow it (not the start frame)
    until the original production target (burn-in end + --prod-units) is reached. The
    analyzer concatenates segments listed in manifest["previous_segments"].
Starts (--start, not with prodcont)
  walk    : the model's own initial fold for this seed (the default; every run before 2026-12-29).
  compact : that fold with every bead moved toward the centre of the sphere by --compact-scale (0.6), the second
    kind of start of the research-grade standard, as in the component studies. Distances at every scale begin at
    0.6 of the walk's; the bounded soft core and the bonds push the chain back out.
Output is never overwritten. Not an RNG-exact restart format.
"""
import argparse, hashlib, json, math, os, platform, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--src", required=True, type=Path)
p.add_argument("--model", required=True, type=Path)
p.add_argument("--seed", required=True, type=int, help="model seed: sets the initial fold and the noise stream")
p.add_argument("--dt", type=float, required=True)
p.add_argument("--mode", choices=["dtcheck", "burnprod", "fromstart", "prodcont"], required=True)
p.add_argument("--start", choices=["walk", "compact"], default="walk", help="kind of starting state (not with prodcont)")
p.add_argument("--compact-scale", type=float, default=0.6, help="--start compact: factor applied to every coordinate")
p.add_argument("--platform", default="CUDA", help="OpenMM platform; anything but CUDA is for tests of this script without a GPU")
p.add_argument("--units", type=float, default=0, help="dtcheck: reduced units to run")
p.add_argument("--frame-units", type=float, required=True)
p.add_argument("--check-units", type=float, default=1000)
p.add_argument("--min-burn", type=float, default=100000)
p.add_argument("--max-burn", type=float, default=500000)
p.add_argument("--plateau-window", type=float, default=100000)
p.add_argument("--plateau-tol", type=float, default=0.015)
p.add_argument("--prod-units", type=float, default=250000)
p.add_argument("--output", required=True, type=Path)
p.add_argument("--continue-from", type=Path, help="prodcont: the interrupted (or previous) production segment")
a = p.parse_args()
if a.mode == "prodcont" and a.start != "walk":
    sys.exit("--start applies to a new run; a continuation keeps the start of the run it continues")
if not 0 < a.compact_scale < 1:
    sys.exit("--compact-scale must lie between 0 and 1")
sys.path.insert(0, str(a.src))
import chromatin_studio
from chromatin_studio.openmm_native import NativePolymerSimulation
from chromatin_studio.calibration import config_fingerprint
from chromatin_studio.schema import checked_config

a.output.mkdir(parents=True, exist_ok=False)
config = json.loads(a.model.read_text())
config["simulation"]["dt"] = a.dt
config["seed"] = a.seed
config = checked_config(config)
t0 = time.monotonic()
prev = None
if a.mode == "prodcont":
    prev = json.loads((a.continue_from / "manifest.json").read_text())
    if prev["seed"] != a.seed or prev["dt"] != a.dt or "burn_in" not in prev:
        sys.exit("continue-from must be a production segment of the same seed and dt")
    segment = int(prev.get("segment", 0)) + 1
    nb = prev["beads"]
    frames_prev = (a.continue_from / "coords.f32").stat().st_size // (nb * 3 * 4)
    start = np.memmap(a.continue_from / "coords.f32", dtype=np.float32, mode="r").reshape(-1, nb, 3)[frames_prev - 1].astype(float)
    t_last = prev.get("segment_start_time", prev["production_start_time"]) + (frames_prev - 1 + (1 if prev.get("segment") else 0)) * prev["frame_interval_reduced"]
    sim = NativePolymerSimulation(config, platform=a.platform, precision="mixed", noise_seed=a.seed + 1_000_003 * segment)
    sim.set_positions(start)
    sim._sim.step_count, sim._sim.time = int(round(t_last / a.dt)), float(t_last)
    start_record = prev.get("start", {"kind": "walk"})
else:
    sim = NativePolymerSimulation(config, platform=a.platform, precision="mixed")
    start_record = {"kind": "walk"}
    if a.start == "compact":
        sim.set_positions(a.compact_scale * np.asarray(sim.positions, dtype=float))
        start_record = {"kind": "compact", "scale": a.compact_scale,
                        "what": "the seed's initial fold with every coordinate multiplied by the scale (centre of the sphere fixed)"}
init_s = time.monotonic() - t0
n = sim.n_chromatin
SEP, EDGE = 515, 1000


def steps_for(units):
    s = units / a.dt
    if abs(s - round(s)) > 1e-6:
        sys.exit(f"{units} units is not a whole number of steps at dt {a.dt}")
    return int(round(s))


def now():
    return datetime.now(timezone.utc).isoformat()


manifest = {"purpose": "70k-bead jusuf2026 bare chain, source geometry (35 x 2 Mb, density 0.3 sphere): " + a.mode,
            "status": "running", "started_utc": now(), "seed": a.seed, "dt": a.dt, "beads": n, "mode": a.mode, "start": start_record,
            "model_path": str(a.model), "model_fingerprint_with_dt_seed": config_fingerprint(config),
            "init_seconds": init_s, "args": {k: str(v) for k, v in vars(a).items()},
            "application_version": chromatin_studio.__version__, "backend": sim.backend_metadata,
            "source_sha256": {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                              for f in sorted((a.src / "chromatin_studio").glob("*.py"))},
            "python": sys.version, "platform": platform.platform(), "units": "reduced; uncalibrated"}


def write_manifest():
    tmp = a.output / "manifest.json.tmp"
    tmp.write_text(json.dumps(manifest, indent=2, default=str))
    os.replace(tmp, a.output / "manifest.json")


diag = open(a.output / "diag.jsonl", "x")


def record(phase):
    x = np.asarray(sim.positions[:n], dtype=float)
    D = x[EDGE + SEP:n - EDGE] - x[EDGE:n - EDGE - SEP]
    b = np.linalg.norm(np.diff(x, axis=0), axis=1)
    rec = {"phase": phase, "step": sim.step_count, "time": float(sim.time), "wall_s": time.monotonic() - t0,
           "r2_515_interior": float(np.mean(np.sum(D * D, axis=1))),
           "rg": float(np.sqrt(np.mean(np.sum((x - x.mean(0)) ** 2, axis=1)))),
           "bond_mean": float(b.mean()), "bond_max": float(b.max()),
           "max_radius": float(np.max(np.linalg.norm(x, axis=1)))}
    if not np.isfinite(x).all():
        raise FloatingPointError("nonfinite coordinates")
    diag.write(json.dumps(rec) + "\n"); diag.flush()
    return rec, x


write_manifest()
started = time.monotonic()
try:
    if a.mode == "dtcheck":
        coords = open(a.output / "coords.f32", "xb")
        fs, total = steps_for(a.frame_units), steps_for(a.units)
        _, x = record("dtcheck"); coords.write(x.astype(np.float32).tobytes())
        while sim.step_count < total:
            sim.step(fs)
            _, x = record("dtcheck"); coords.write(x.astype(np.float32).tobytes()); coords.flush()
        coords.close()
        manifest.update(frame_interval_reduced=a.frame_units, frames=total // fs + 1)
    elif a.mode == "prodcont":
        fi = prev["frame_interval_reduced"]
        target = prev["burn_in"]["end_step"] + steps_for(a.prod_units)
        manifest.update(segment=segment, burn_in=prev["burn_in"], production_start_time=prev["production_start_time"],
                        frame_interval_reduced=fi, segment_start_time=float(sim.time),
                        continued_from=str(a.continue_from), continued_from_frames=int(frames_prev),
                        start_positions="float32 last whole frame of continued_from/coords.f32",
                        previous_segments=prev.get("previous_segments", []) + [str(a.continue_from)],
                        coords_file="coords.f32: frames that follow the previous segment's last frame (start frame not repeated)")
        write_manifest()
        coords = open(a.output / "coords.f32", "xb")
        fs = steps_for(fi); k = 0
        while sim.step_count < target:
            sim.step(fs); k += 1
            _, x = record("prod"); coords.write(x.astype(np.float32).tobytes()); coords.flush()
            if k % 50 == 0:
                el = time.monotonic() - started
                manifest.update(production_frames=k, elapsed_seconds=el, steps_per_second=k * fs / el,
                                eta_hours=(target - sim.step_count) / (k * fs / el) / 3600)
                write_manifest()
        coords.close()
        manifest.update(production_frames=k)
    elif a.mode == "fromstart":
        manifest.update(burn_in={"verdict": "none: frames are saved from the first state; the analysis sets the burn-in",
                                 "end_time": float(sim.time), "end_step": sim.step_count},
                        production_start_time=float(sim.time), frame_interval_reduced=a.frame_units,
                        coords_file="coords.f32 (float32, frames x beads x 3); frame k at production_start_time + k*frame_interval; frame 0 is the starting state")
        write_manifest()
        coords = open(a.output / "coords.f32", "xb")
        fs = steps_for(a.frame_units); target = sim.step_count + steps_for(a.prod_units)
        _, x = record("prod"); coords.write(x.astype(np.float32).tobytes()); coords.flush()
        k = 0
        while sim.step_count < target:
            sim.step(fs); k += 1
            _, x = record("prod"); coords.write(x.astype(np.float32).tobytes()); coords.flush()
            if k % 50 == 0:
                el = time.monotonic() - started
                manifest.update(production_frames=k + 1, elapsed_seconds=el, steps_per_second=sim.step_count / el,
                                eta_hours=(target - sim.step_count) / (sim.step_count / el) / 3600)
                write_manifest()
        coords.close()
        manifest.update(production_frames=k + 1)
    else:
        cs = steps_for(a.check_units)
        hist = [record("burn")[0]]
        verdict = None
        while verdict is None:
            sim.step(cs)
            hist.append(record("burn")[0])
            t = np.array([h["time"] for h in hist]); v = np.array([h["r2_515_interior"] for h in hist])
            if t[-1] >= a.min_burn:
                w = t >= t[-1] - a.plateau_window
                slope = np.polyfit(t[w], v[w], 1)[0]
                rel = slope * a.plateau_window / v[w].mean()
                manifest.update(burn_time=float(t[-1]), burn_r2_515=float(v[w].mean()), burn_rel_change=float(rel))
                if abs(rel) < a.plateau_tol:
                    verdict = "levelled"
                elif t[-1] >= a.max_burn - 1e-9:
                    verdict = "budget reached, not levelled"
            if len(hist) % 10 == 0:
                manifest.update(elapsed_seconds=time.monotonic() - started, steps_per_second=sim.step_count / (time.monotonic() - started))
                write_manifest()
        np.save(a.output / "burnin_final_positions.npy", np.asarray(sim.positions, dtype=float))
        manifest.update(burn_in={"verdict": verdict, "end_time": float(sim.time), "end_step": sim.step_count,
                                 "rel_change_over_window": manifest.get("burn_rel_change"),
                                 "window_units": a.plateau_window, "tolerance": a.plateau_tol},
                        production_start_time=float(sim.time), frame_interval_reduced=a.frame_units,
                        coords_file="coords.f32 (float32, frames x beads x 3); frame k at production_start_time + k*frame_interval")
        write_manifest()
        coords = open(a.output / "coords.f32", "xb")
        fs = steps_for(a.frame_units); target = sim.step_count + steps_for(a.prod_units)
        _, x = record("prod"); coords.write(x.astype(np.float32).tobytes())
        k = 0
        while sim.step_count < target:
            sim.step(fs); k += 1
            _, x = record("prod"); coords.write(x.astype(np.float32).tobytes()); coords.flush()
            if k % 50 == 0:
                done = sim.step_count - manifest["burn_in"]["end_step"]
                el = time.monotonic() - started
                manifest.update(production_frames=k + 1, elapsed_seconds=el, steps_per_second=sim.step_count / el,
                                eta_hours=(target - sim.step_count) / (sim.step_count / el) / 3600)
                write_manifest()
        coords.close()
        manifest.update(production_frames=k + 1)
    np.save(a.output / "final_positions.npy", np.asarray(sim.positions, dtype=float))
    el = time.monotonic() - started
    manifest.update(status="complete", finished_utc=now(), end_time=float(sim.time), total_steps=sim.step_count,
                    elapsed_seconds=el, steps_per_second=sim.step_count / el)
except BaseException as exc:
    manifest.update(status="failed", finished_utc=now(), error=f"{type(exc).__name__}: {exc}", end_time=float(sim.time))
    raise
finally:
    diag.close(); write_manifest()
