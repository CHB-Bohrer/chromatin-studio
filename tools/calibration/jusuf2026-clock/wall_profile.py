"""Does the sphere's wall shorten the distances of a chain that fills it? Reads saved frames only; runs no simulation.

    python tools/calibration/jusuf2026-clock/wall_profile.py \
        --traj SEED1,SEED1-cont1,SEED1-cont2 --traj SEED2,SEED2-cont1,SEED2-cont2 --out REPORT.json
    python tools/calibration/jusuf2026-clock/wall_profile.py --npy final_positions.npy --out REPORT.json

A chain in a sphere is folded back at the wall, so two beads a given number of beads apart
are closer on average than in a much larger volume. The effect falls only as (distance) /
(sphere radius); an ideal-chain estimate (docs/SOX2_LOCUS.md, "The wall of every sphere")
puts it at several percent for pairs 50 beads apart even in the 70,000-bead reference
chain. This tool measures it directly in saved configurations: every pair of beads a
given separation apart is sorted by where the bead midway between them sits, in shells of
equal volume from the centre of the sphere to its wall, and the mean square distance and
the contact probability are reported per shell.

What to read in the table:

* inner shells that agree with each other are the value far from any wall;
* the last column, all pairs over the inner shells, is how far the plain chain average
  (what ``references/large-chain/chain-70k-statistics.json`` holds) sits below it.

``--traj`` takes the segment folders of one trajectory in run order (each with
manifest.json and coords.f32: float32, frames x beads x 3), as ``sampling_70k.py`` does;
``--frames`` evenly spaced frames are used per trajectory. ``--npy`` takes single
configurations (beads x 3). Errors are standard errors over blocks of frames (``--blocks``
per trajectory), or over configurations for ``--npy``; with fewer than two of them no
error is given. Nothing is fitted, and the run that saved the frames carries its own
sampling label: at separations the run did not equilibrate, this table is preliminary too.
Folder locations come from the machine's local_paths.yaml (run data stays outside the
repository).
"""

import argparse
import json
import math
import os
import warnings

import numpy as np

DENSITY = 0.3          # beads per unit volume of the 1 kb presets (chromatin_studio/surroundings.py)


def sphere_radius(beads, density=DENSITY):
    return (3.0 * float(beads) / (4.0 * math.pi * float(density))) ** (1.0 / 3.0)


def shell_edges(shells):
    """Outer radius of each equal-volume shell, in units of the sphere radius. The last shell also
    takes beads outside the nominal radius (the wall is soft)."""
    return np.array([((k + 1) / shells) ** (1.0 / 3.0) for k in range(shells)])


def frame_sums(positions, separations, radius, shells, cutoff, edge=0):
    """Per separation and shell: sum of squared distances, number of contacts and number of pairs."""
    positions = np.asarray(positions, dtype=np.float64)
    beads = len(positions)
    radial = np.sqrt(np.sum(positions * positions, axis=1)) / radius
    which = np.minimum(np.searchsorted(shell_edges(shells), radial, side="left"), shells - 1)
    out = np.zeros((len(separations), shells, 3))
    for j, s in enumerate(separations):
        first = np.arange(edge, beads - s - edge)
        if len(first) == 0:
            continue
        d = positions[first + s] - positions[first]
        sq = np.sum(d * d, axis=1)
        shell = which[first + s // 2]
        out[j, :, 0] = np.bincount(shell, weights=sq, minlength=shells)
        out[j, :, 1] = np.bincount(shell, weights=(sq < cutoff * cutoff).astype(float), minlength=shells)
        out[j, :, 2] = np.bincount(shell, minlength=shells)
    return out


def load_trajectory(folders):
    """Frames of one trajectory as a list of memory maps (a repeated first frame of a continued segment is dropped)."""
    parts = []
    for folder in folders:
        with open(os.path.join(folder, "manifest.json")) as handle:
            manifest = json.load(handle)
        beads = int(manifest["beads"])
        path = os.path.join(folder, "coords.f32")
        whole = os.path.getsize(path) // (beads * 3 * 4)
        frames = np.memmap(path, dtype=np.float32, mode="r", shape=(whole, beads, 3))
        if parts and len(frames) and np.array_equal(np.asarray(parts[-1][-1]), np.asarray(frames[0])):
            frames = frames[1:]
        parts.append(frames)
    return parts


def chosen_frames(parts, count):
    """``count`` evenly spaced frames of a trajectory held in parts, in order."""
    total = sum(len(part) for part in parts)
    picks = np.unique(np.linspace(0, total - 1, min(count, total)).round().astype(int))
    starts = np.cumsum([0] + [len(part) for part in parts])
    for pick in picks:
        k = int(np.searchsorted(starts, pick, side="right") - 1)
        yield np.asarray(parts[k][pick - starts[k]], dtype=np.float64)


def summarize(groups, separations, shells, inner):
    """``groups``: one array (separations x shells x 3) per block of frames or per configuration."""
    groups = np.asarray(groups, dtype=float)
    edges = shell_edges(shells)
    inner_shells = max(1, int(np.sum(edges <= inner + 1e-12)))

    def ratio(values):                      # values: groups x ... x 3 -> mean square distance and contact probability
        with np.errstate(invalid="ignore", divide="ignore"):
            return values[..., 0] / values[..., 2], values[..., 1] / values[..., 2]

    def with_error(per_group, pooled):
        if len(per_group) < 2:
            return [float(v) for v in np.atleast_1d(pooled)], None
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)                 # a shell that is empty in every block
            spread = np.nanstd(per_group, axis=0, ddof=1) / np.sqrt(np.maximum(np.sum(np.isfinite(per_group), axis=0), 1))
        return [float(v) for v in np.atleast_1d(pooled)], [float(v) for v in np.atleast_1d(spread)]

    rows = []
    for j, s in enumerate(separations):
        per_shell = groups[:, j]                                            # groups x shells x 3
        whole = per_shell.sum(axis=1)                                       # groups x 3
        inside = per_shell[:, :inner_shells].sum(axis=1)
        r2_shell, p_shell = ratio(per_shell)
        r2_all, p_all = ratio(whole)
        r2_in, p_in = ratio(inside)
        pooled_shell = ratio(per_shell.sum(axis=0))
        pooled_all, pooled_in = ratio(whole.sum(axis=0)), ratio(inside.sum(axis=0))
        row = {"separation_beads": int(s), "pairs": float(whole[:, 2].sum())}
        row["r2_by_shell"], row["r2_by_shell_se"] = with_error(r2_shell, pooled_shell[0])
        row["contact_by_shell"], row["contact_by_shell_se"] = with_error(p_shell, pooled_shell[1])
        (row["r2_all"],), se = with_error(r2_all, pooled_all[0])
        row["r2_all_se"] = None if se is None else se[0]
        (row["r2_inner"],), se = with_error(r2_in, pooled_in[0])
        row["r2_inner_se"] = None if se is None else se[0]
        with np.errstate(invalid="ignore", divide="ignore"):                # a block without an inner contact gives no ratio
            contact_ratio = np.where(p_in > 0, p_all / p_in, np.nan)
        (row["all_over_inner"],), se = with_error(r2_all / r2_in, pooled_all[0] / pooled_in[0])
        row["all_over_inner_se"] = None if se is None else se[0]
        (row["contact_all_over_inner"],), se = with_error(contact_ratio, pooled_all[1] / pooled_in[1] if pooled_in[1] > 0 else float("nan"))
        row["contact_all_over_inner_se"] = None if se is None else se[0]
        rows.append(row)
    return {"shell_outer_radius_over_sphere_radius": [float(e) for e in edges], "inner_shells": inner_shells,
            "inner_radius_over_sphere_radius": float(edges[inner_shells - 1]), "groups": int(len(groups)), "rows": rows}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--traj", action="append", default=[], help="segment folders of one trajectory, in run order, comma separated")
    ap.add_argument("--npy", action="append", default=[], help="one saved configuration (beads x 3)")
    ap.add_argument("--out", required=True, help="report file (JSON), outside the repository")
    ap.add_argument("--separations", default="5,10,20,50,100,125,150,200,500,515")
    ap.add_argument("--frames", type=int, default=200, help="evenly spaced frames used per trajectory")
    ap.add_argument("--blocks", type=int, default=4, help="blocks of frames per trajectory (the unit of the error bars)")
    ap.add_argument("--shells", type=int, default=10, help="shells of equal volume between centre and wall")
    ap.add_argument("--inner", type=float, default=0.6, help="shells whose outer radius is within this fraction of the sphere radius count as far from the wall")
    ap.add_argument("--radius", type=float, default=None, help="sphere radius; default: from the number of beads at density 0.3")
    ap.add_argument("--cutoff", type=float, default=1.5, help="contact radius")
    ap.add_argument("--edge", type=int, default=1000, help="beads left out at each chain end")
    a = ap.parse_args(argv)
    if not a.traj and not a.npy:
        raise SystemExit("Give --traj or --npy.")
    separations = [int(x) for x in a.separations.split(",")]
    groups, sources, radius = [], [], a.radius

    def add(frames, name):
        nonlocal radius
        sums = None
        for positions in frames:
            if radius is None:
                radius = sphere_radius(len(positions))
            one = frame_sums(positions, separations, radius, a.shells, a.cutoff, a.edge)
            sums = one if sums is None else sums + one
        if sums is not None:
            groups.append(sums)
            sources.append(name)

    for folders in a.traj:
        parts = load_trajectory([f for f in folders.split(",") if f])
        frames = list(chosen_frames(parts, a.frames))
        size = max(1, len(frames) // max(1, a.blocks))
        for k in range(0, len(frames) - size + 1, size):
            add(frames[k:k + size], f"{os.path.basename(os.path.normpath(folders.split(',')[-1]))} frames {k}-{k + size - 1} of {len(frames)} chosen")
    for path in a.npy:
        add([np.load(path)], os.path.basename(os.path.dirname(os.path.abspath(path))) + "/" + os.path.basename(path))
    report = {"what": "Mean square distance and contact probability along a chain by the radial position of the pair's middle bead",
              "evidence": "engine output read from saved frames (simulation), not a measurement; carries the sampling label of the run that saved them",
              "sphere_radius": radius, "contact_radius": a.cutoff, "edge_beads": a.edge, "sources": sources,
              **summarize(groups, separations, a.shells, a.inner)}
    with open(a.out, "w") as handle:
        json.dump(report, handle, indent=1)
    edges = report["shell_outer_radius_over_sphere_radius"]
    print(f"sphere radius {radius:.3f}; {len(groups)} blocks or configurations; shells end at r/R = " + " ".join(f"{e:.2f}" for e in edges))
    print(f"'inner' = the first {report['inner_shells']} shells (r/R <= {report['inner_radius_over_sphere_radius']:.2f})")
    print("mean square distance by shell, as a fraction of the inner shells:")
    for row in report["rows"]:
        line = " ".join(f"{v / row['r2_inner']:6.3f}" for v in row["r2_by_shell"])
        se = "" if row["all_over_inner_se"] is None else f" +- {row['all_over_inner_se']:.3f}"
        print(f"  s {row['separation_beads']:4d}: {line}   all pairs / inner {row['all_over_inner']:.3f}{se}   (inner {row['r2_inner']:.2f}, all {row['r2_all']:.2f})")
    print(f"contact probability (radius {a.cutoff:g}), all pairs over inner shells:")
    for row in report["rows"]:
        se = "" if row["contact_all_over_inner_se"] is None else f" +- {row['contact_all_over_inner_se']:.3f}"
        print(f"  s {row['separation_beads']:4d}: {row['contact_all_over_inner']:.3f}{se}")
    return report


if __name__ == "__main__":
    main()
