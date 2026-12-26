# Enhancer-promoter stickiness: does it form a permanent hub?

The Jusuf 2026 model gives 11 beads of its 2 Mb unit a mutual attraction of 3 kT. Written on this
engine's soft core that is a well of 4.8 kT at radius 2, 12.8 times the depth the core can balance
(`chromatin_studio/stability.py`). The static limit says what the lowest-energy state is. This
folder measures what happens in a run, and what a well below the limit costs in contacts.

- `hub_test.py run --arm {published,capped,none} --start {walk,hub} --out <folder>`: 8 replicas of
  `jusuf2026_1kb` (loop extrusion on) on the compiled engine at a reaction interval of 1, recording
  the positions of the 11 sticky beads. `--start hub` first pulls the beads together with temporary
  wells and records from the moment the arm's own well takes over. Each replica writes an exact
  checkpoint every few minutes and continues from it when the command is given again.
- `hub_test.py report --out <folder> --json <summary>`: largest cluster over time, whether a
  gathered hub loses beads, how often sticky pairs are in contact in each arm, and the sampling
  label of `chromatin_studio/sampling.py`.
- `hub_figure.py <summary> <figure folder>`: paper figure `ep-hub.png`.

`<folder>` is run data: put it under `runs_dir` of `local_paths.yaml`, not in the repository. The
summary used by the paper is `docs/paper/data/ep-stickiness.json`.

The runs of 2026-12-26 (cloud, 4 CPU cores, about 2.5 hours) are short: 8,000 time units from a
normal start and 4,000 from a gathered start, with no measured relaxation time. Their label is
**preliminary**. They answer whether a hub survives and whether one forms quickly; they do not
give a formation rate, and the contact frequencies carry errors of 30 to 50%.
