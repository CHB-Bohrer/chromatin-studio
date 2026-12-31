"""Research-grade production runs of the contact calibration, in order of importance, restartable.

The quick runs of 2026-12-25 found why raw contacts of the 1 kb chain and the 200 bp reference
differed, but they were about one relaxation time long. This driver runs the same comparison
and the marked reference to the standard in docs/RESEARCH_GRADE.md: run lengths are set from
relaxation times it measures first (5.5 of them for burn-in, 11 for production), 16 replicas
for everything something is fitted to, a second start, half the time step and a doubled chain.

    python production.py --out <folder outside the repository> --list          # the cases and their state
    python production.py --out <folder> [--threads 8] [--only CASE ...] [--until CASE]

Every case is one command of the scripts in this folder. A finished case is skipped; an
interrupted one continues from its saved state (the scripts checkpoint every 10 minutes), so
the driver can be stopped at any time and started again with the same arguments. ``--threads``
sets the CPU cores used (each replica runs on one core at a time). Needs numba.

The output folder belongs under ``runs_dir`` of local_paths.yaml; without ``--out`` the driver
uses ``<runs_dir>/contacts-research-grade``.

Order (most important first):

  relax-1kb, relax-200bp     relaxation times tau(s) of the two unmarked chains
  match                      16 replicas of each chain: size and contacts against separation
  match-start, match-halfdt, match-double
                             the same from a swollen start, at half the time step, at 800 kb; the last two are
                             companion cases and start half of their replicas from each kind of start
                             (``--companion-replicas``, default 16: 8 + 8, which lets the comparison of the two
                             kinds of start fail for the 200 bp chain's contacts up to 20 kb; see start_power.py)
  grade                      polymer_grade.py: the sampling block of the comparison
  reference, reference-start marked 200 bp reference, 3 mark depths x 16 replicas, two starts
  reference-grade            reference_compare.py: halves and the two starts
  scan, validate             the 1 kb rule fitted to the reference and scored on held-out layouts
"""
import argparse
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
# Lengths used until a relaxation time has been measured in this folder (steps). From the cloud
# runs of 2026-12-25: 1 kb chain 0.62 million steps at its slowest; the 200 bp chain is estimated,
# not measured, at about 9 times that (five nucleosomes per bead and a smaller step).
TAU_GUESS = {"coarse_walled": 620_000, "fine": 5_500_000}
EPS1 = ["0.1", "0.2", "0.3", "0.45", "0.6", "0.8"]          # all below the 1 kb chain's collapse depth, 0.89 kT
CROSS = ["0", "0.25", "0.5", "0.75"]


def tau(out, model):
    """Slowest measured relaxation time of a model (steps), and whether every separation is resolved."""
    path = os.path.join(out, "relax", f"relaxation-{model}.json")
    if not os.path.exists(path):
        return TAU_GUESS[model], None
    rows = [(v["tau_steps"] or v["lower_bound_steps"], v["resolved"]) for v in json.load(open(path))["vector"].values()]
    return max(r[0] for r in rows), all(r[1] for r in rows)


def lengths(out, model, factor=1.0):
    t = tau(out, model)[0] * factor
    up = lambda x: int(math.ceil(x / 100_000) * 100_000)
    return up(5.5 * t), up(11 * t)


def has_models(path, *names):
    if not os.path.exists(path):
        return False
    models = json.load(open(path)).get("models", {})
    return all(n in models for n in names)


def cases(out, marked_factor=2.0, companion_replicas=16):
    py = [sys.executable]
    wc, pc = lengths(out, "coarse_walled")
    wf, pf = lengths(out, "fine")
    wf2, pf2 = lengths(out, "fine", marked_factor)          # marked chains are slower than unmarked ones; graded afterwards
    wc2, pc2 = lengths(out, "coarse_walled", marked_factor)
    d = lambda *p: os.path.join(out, *p)
    match = lambda folder, extra: py + [os.path.join(HERE, "polymer_match.py"), "--out", d(folder), "--models", "coarse_walled", "fine",
                                        "--sample-every", "5000"] + extra
    ref = lambda folder, extra: py + [os.path.join(HERE, "run_reference.py"), "--out", d(folder), "--backend", "cpu", "--mM", "matched",
                                      "--eps", "0.2", "0.4", "0.8", "--per-eps", "16", "--warmup", str(wf2), "--production", str(pf2),
                                      "--sample-every", "5000"] + extra
    scan = lambda phase: py + [os.path.join(HERE, "scan_contacts.py"), "--ref", d("reference"), "--out", d("scan"), "--phase", phase,
                               "--replicas", "12", "--warmup", str(wc2), "--steps", str(pc2), "--sample-every", "2000",
                               "--gamma", "1.0", "--eps1"] + EPS1 + ["--cross"] + CROSS
    return [
        ("relax-1kb", py + [os.path.join(HERE, "relaxation.py"), "--model", "coarse_walled", "--out", d("relax"), "--steps", "10000000",
                            "--replicas", "8"], os.path.exists(d("relax", "relaxation-coarse_walled.json"))),
        ("relax-200bp", py + [os.path.join(HERE, "relaxation.py"), "--model", "fine", "--out", d("relax"), "--steps", "80000000",
                              "--replicas", "8", "--save-frames"], os.path.exists(d("relax", "relaxation-fine.json"))),
        ("match", match("main", ["--replicas", "16", "--coarse-warmup", str(wc), "--coarse-production", str(pc),
                                 "--warmup", str(wf), "--production", str(pf)]), has_models(d("main", "polymer-match.json"), "coarse_walled", "fine")),
        ("match-start", match("start", ["--replicas", "8", "--seed", "11", "--start-fraction", "1.3", "--coarse-warmup", str(wc),
                                        "--coarse-production", str(pc), "--warmup", str(wf), "--production", str(pf)]),
         has_models(d("start", "polymer-match.json"), "coarse_walled", "fine")),
        ("match-halfdt", match("halfdt", ["--replicas", str(companion_replicas), "--seed", "12", "--start-fraction", "0.85", "1.3",
                                          "--coarse-dt", "0.004", "--ddt", "0.0005",
                                          "--coarse-warmup", str(2 * wc), "--coarse-production", str(2 * pc),
                                          "--warmup", str(2 * wf), "--production", str(2 * pf)]),
         has_models(d("halfdt", "polymer-match.json"), "coarse_walled", "fine")),
        ("match-double", match("double", ["--replicas", str(companion_replicas), "--seed", "13", "--start-fraction", "0.85", "1.3",
                                          "--beads", "800", "--coarse-warmup", str(2 * wc),
                                          "--coarse-production", str(2 * pc), "--warmup", str(2 * wf), "--production", str(2 * pf)]),
         has_models(d("double", "polymer-match.json"), "coarse_walled", "fine")),
        ("grade", py + [os.path.join(HERE, "polymer_grade.py"), d("main"), "--relaxation", d("relax"), "--other-start", d("start"),
                        "--half-dt", d("halfdt"), "--double", d("double"), "--max-kb", "50"], False),   # the doubled chain's own
        # relaxation time is not measured and its split R-hat exceeds the limit beyond 100 kb: nothing is compared beyond 50 kb
        ("reference", ref("reference", []), os.path.exists(d("reference", "reference.npz"))),
        ("reference-start", ref("reference-start", ["--start-fraction", "1.3"]), os.path.exists(d("reference-start", "reference.npz"))),
        ("reference-grade", py + [os.path.join(HERE, "reference_compare.py"), d("reference"), d("reference-start"), "--relaxation", d("relax")], False),
        ("scan", scan("scan"), os.path.exists(d("scan", "scan.json"))),
        ("validate", scan("validate"), os.path.exists(d("scan", "validate.json"))),
    ]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--only", nargs="+", default=None)
    ap.add_argument("--until", default=None, help="stop after this case")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--marked-factor", type=float, default=2.0,
                    help="run length of marked chains in units of the unmarked chain's (attraction slows a chain; the "
                         "reference-grade case then tests halves and the two starts)")
    ap.add_argument("--companion-replicas", type=int, default=16,
                    help="replicas of the half-step and the doubled case, half from each kind of start (an even number)")
    a = ap.parse_args()
    if a.companion_replicas % 2:
        ap.error("--companion-replicas must be even: half start from each kind of start")
    if a.out is None:
        sys.path.insert(0, REPO)
        from chromatin_studio import local_paths
        a.out = os.path.join(str(local_paths.get("runs_dir")), "contacts-research-grade")
    os.makedirs(a.out, exist_ok=True)
    env = dict(os.environ, CHAIN_BACKEND="cpu")
    if a.threads:
        env["NUMBA_NUM_THREADS"] = str(a.threads)
    names = [c[0] for c in cases(a.out, a.marked_factor)]
    for name in names:
        case = next(c for c in cases(a.out, a.marked_factor) if c[0] == name)          # lengths are read again once tau is measured
        _, command, done = case
        if a.only and name not in a.only:
            continue
        if a.list:
            print(f"{'done   ' if done else 'to run '} {name}: {' '.join(command[1:])}")
            continue
        if done:
            print(f"{name}: finished, skipped", flush=True)
        else:
            print(f"{name}: {' '.join(command)}", flush=True)
            with open(os.path.join(a.out, "production.log"), "a") as log:
                log.write(f"{name}: {' '.join(command)}\n")
            subprocess.run(command, env=env, check=True)
        if name.startswith("relax"):
            model = "coarse_walled" if name == "relax-1kb" else "fine"
            t, ok = tau(a.out, model)
            print(f"   slowest relaxation time of {model}: {t:,.0f} steps" + ("" if ok else " (NOT resolved: run relaxation.py longer)"), flush=True)
        if a.until == name:
            break


if __name__ == "__main__":
    main()
