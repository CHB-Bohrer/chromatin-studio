# Bead-interior calibration (1 kb beads, K = 5 nucleosome sites)

How should a 1 kb bead's rates depend on the states of the five nucleosome sites inside it?
These scripts measure bead-level rates in a nucleosome-resolution reference (one bead per
nucleosome) and compare four ways of setting them. Run data stays outside the repository
(`<runs_dir>/bead-interior/`, see `local_paths.yaml`). First run: 2026-12-06.

| Script | What it does |
| --- | --- |
| `gpu_reference.py` | Batched PyTorch copy of the engine's rules for one reader on a nucleosome chain (bonds, bending, wall, Euler–Maruyama; release then capture each step; competing-exponential capture). Runs on CUDA or CPU. |
| `run_reference.py` | `--job kilic`: 12-nucleosome arrays at 0–100% H3K9me3 and the mononucleosome (the `hp1_mark_density` design, 128 replicas per case). `--job patterns`: three beads of 5 sites; the centre bead takes all 3^5 = 243 site patterns (no nucleosome / unmodified / H3K9me3), random flanks, 16 replicas each. |
| `parity.py` | Batched reference against the CPU engine's `hp1_mark_density` run (hazard 1.0). |
| `episodes.py` | Bond logs to bead visits (merge gap 1.0, as the study), array episodes and rebinding events. |
| `calibrate.py`, `analyze.py` | The four methods (below) and their scores; `plots.py` draws Figures 1–6 from `results.pkl` (a separate process: numpy's LAPACK and torch's OpenMP runtime collide in this Windows env). |
| `engine_table.py` | Turns the lookup result into the engine's `bead_rate_table` (capture and release factors per count class, relative to the engine's per-site rule, 1 at a fully marked bead). Output is `HP1_BEAD_RATES_K5` in `chromatin_studio/schema.py`. |
| `species.py`, `run_classes.py`, `class_analysis.py` | Every factor of `coarse_1kb` (HP1-like reader, Sox2-like TF, p300) with literature site-kind affinities; each count class of its kinds in 8 arrangements x 8 replicas; tables and Figures 8-9 per association hazard. |
| `paper_figures.py` | The paper's method, reference-check, held-out, arrangement and hazard figures (`docs/paper/figures/cal-bead-*.png`). |
| `spreading.py`, `spreading_analysis.py` | Contact probability c(\|i−j\|) on the reference chain and mark spreading inside beads (Figure 7). |

Bead-level quantities per configuration: residence on the bead including rebinding inside it,
arrival rate from bulk, and the probability that a visit ends in bulk rather than at a neighbour.

Methods: **lookup** (pooled reference values per count class: n H3K9me3, n unmodified; 21 classes),
**mean-field** (the engine's sum rule with rebinding p = λA/(1+λA), fitted on the two homogeneous
beads only), **surrogate** (small neural network on one-hot site states, five-fold cross-validated,
mirror-symmetric), **Markov lumping** (site-to-site rebinding kernel w(d) fitted by maximum
likelihood on all release events, lumped exactly onto the bead with the fundamental matrix).

Environment on Home_PC: `simlive` conda env (torch 2.14 + CUDA, matplotlib); run `plots.py` and
`spreading_analysis.py` with the env root and `Library/bin` on PATH.

Commands used (2026-12-06, CPU, because the GPU was reserved for the 70k clock run):

```
python run_reference.py --job kilic --on-rate 1.0 --replicas 128 --time 10000 --out RUNS
python run_reference.py --job kilic --on-rate 0.8 --replicas 128 --time 10000 --seed 2027 --out RUNS
python run_reference.py --job patterns --on-rate 0.8 --replicas 16 --time 5000 --chunk J/4 --out RUNS   # J = 0..3
python spreading.py RUNS/contacts-r1.5.json
python analyze.py RUNS OUT ; python plots.py OUT ; python parity.py RUNS/kilic-h1.npz engine_hp1_2026-11-22.json OUT/parity-h1.json
python spreading_analysis.py RUNS/contacts-r1.5.json OUT
```

In the engine (2026-12-06): `coarse_1kb`'s HP1-like reader uses the count table and H3K9me3 uses `interior_spread_factor` 1.72. The table was fitted with the reference reader's affinity ratio (unmodified 0.05 of marked) and release ratio (x1.6); `coarse_1kb`'s placeholder reader has a smaller unmodified affinity, so the unmodified classes there are an extrapolation.

Second round (2026-12-06 evening, CPU, 7 processes x 2 threads, about 1 h):

```
for h in 0.8 0.2 3.2: run_classes.py --species {hp1,activator} --on-rate h --chunk {0,1}/2 --out RUNS_B ; run_classes.py --species p300 --on-rate h --out RUNS_B
python class_analysis.py RUNS_B OUT_B
python paper_figures.py RUNS OUT RUNS_B docs/paper/figures
```
