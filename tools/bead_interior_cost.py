"""Measure what the bead interior (nucleosome sites inside 1 kb beads) costs.

Runs the `coarse_1kb` preset on the NumPy engine with K = 1, 5 and 10
nucleosome sites per bead and reports milliseconds per step for the Brownian
move (3D mechanics) and for the reaction step (binding, nucleosomes, marks,
cohesin, genes) separately, plus the integration substeps the safety check
chose. It also lists the substeps chosen at step 0 for every preset.
Short timing runs only (no scientific result); output is JSON on stdout.

    python tools/bead_interior_cost.py [--steps 300]
"""
import argparse, json, platform, sys, time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from chromatin_studio.engine import Simulation  # noqa: E402
from chromatin_studio.schema import PRESETS, checked_config, preset_config  # noqa: E402


def timed(config, steps):
    sim = Simulation(checked_config(config))
    sim.step(20)                                   # warm-up, fills bonds
    move = react = 0.0
    substeps = []
    for _ in range(steps):
        t0 = time.perf_counter()
        sim._brownian_move()
        sim.validate_positions()
        t1 = time.perf_counter()
        sim.advance_reactions(sim.dt)
        sim.advance_bookkeeping(sim.dt)
        t2 = time.perf_counter()
        move += t1 - t0
        react += t2 - t1
        substeps.append(sim.last_substeps)
    return {"move_ms": 1000 * move / steps, "reactions_ms": 1000 * react / steps,
            "total_ms": 1000 * (move + react) / steps, "max_substeps": max(substeps),
            "steps_with_substeps": sum(s > 1 for s in substeps),
            "chromatin_bonds": sum(b["kind"] == "chromatin" for b in sim.bindings),
            "sites": sim.n_sites}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=int, default=300)
    args = parser.parse_args()
    report = {"machine": platform.processor() or platform.machine(), "python": platform.python_version(),
              "steps": args.steps, "bead_interior": {}, "preset_substeps": {}}
    for k in (1, 5, 10):
        config = preset_config("coarse_1kb")
        config["chromatin"]["nucleosomes_per_bead"] = k
        report["bead_interior"][str(k)] = timed(config, args.steps)
    for preset in PRESETS:
        sim = Simulation(checked_config(preset_config(preset["id"])))
        report["preset_substeps"][preset["id"]] = sim.integration_substeps()
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
