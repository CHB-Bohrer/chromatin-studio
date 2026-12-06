"""Mark spreading inside 1 kb beads: donor weights and domain growth, reference vs bead rules.

Reference (one bead per nucleosome): an unmarked site i gains the mark at
spread x sum_j c(|i-j|) m_j, with c(d) the measured contact probability at
radius 1.5 (spreading.py; mean-field in contacts). Bead rules for K = 5 sites:

  engine     the current rule: each other site of the own bead and each site of the two
             adjacent (always contacting) beads weighs 1/K
  meanfield  the engine rule times one factor s, fitted so the fully marked bead matches
  lookup     per (marked sites in own bead, marked sites in the two neighbours) class: the
             reference's mean donor count for unmarked sites, tabulated
  kernel     lumped kernel: site weights c(|i-j|) inside the own and adjacent beads, i.e. the
             reference kernel truncated at the bead neighbourhood (positions inside the bead kept)

Domain growth: a permanent nucleation bead (5 marked sites) in the middle of 80 beads (400 sites),
spread and decay rates of the coarse_1kb H3K9me3 mark (0.02, 0.002), 256 replicas, discrete
time 0.25. Usage: spreading_analysis.py CONTACTS.json OUT_DIR
"""
import itertools, json, os, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

K, SPREAD, DECAY = 5, 0.02, 0.002
cont = json.load(open(sys.argv[1]))
out = sys.argv[2]
os.makedirs(out, exist_ok=True)
c = np.array(cont["contact_by_distance"])
c[0] = 0.0
# The reference kernel is kept to |i-j| <= 9, the largest separation inside a bead and its two
# neighbours: longer-range contacts are bead-bead 3D contacts in the 1 kb model, not a bead-interior rule.
ext = np.r_[c[:10], np.zeros(50)]


def weights(n, rule, s=1.0):
    W = np.zeros((n, n))
    d = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    if rule == "reference":
        W = ext[np.clip(d, 0, len(ext) - 1)].copy()
    else:
        b = np.arange(n) // K
        near = np.abs(b[:, None] - b[None, :]) <= 1
        W = np.where(near, ext[np.clip(d, 0, len(ext) - 1)] if rule == "kernel" else s / K, 0.0)
    np.fill_diagonal(W, 0)
    return W


# --- donor counts for a bead and its neighbours: 2^15 patterns sampled
rng = np.random.default_rng(3)
P = rng.integers(0, 2, size=(20000, 3 * K))
centre = slice(K, 2 * K)
Wr, We, Wk = weights(3 * K, "reference"), weights(3 * K, "engine"), weights(3 * K, "kernel")
Dr, De, Dk = P @ Wr.T, P @ We.T, P @ Wk.T                      # donor count per site
full = np.ones(3 * K)
s_fit = (full @ Wr.T)[K + 2] / (full @ We.T)[K + 2]
nb = P[:, centre].sum(1); nn = P[:, :K].sum(1) + P[:, 2 * K:].sum(1)
table = {}
for i in range(len(P)):
    for site in range(K, 2 * K):
        if P[i, site] == 0:
            table.setdefault((nb[i], nn[i]), []).append(Dr[i, site])
tab = {k: np.mean(v) for k, v in table.items()}
Dl = np.array([[tab.get((nb[i], nn[i]), np.nan)] * (3 * K) for i in range(len(P))])
mask = P[:, centre] == 0


def err(D):
    x, y = Dr[:, centre][mask], D[:, centre][mask]
    return float(np.sqrt(np.mean((y - x) ** 2)) / np.mean(x))


scores = {"engine": err(De), "meanfield": err(De * s_fit), "lookup": err(Dl),
          "kernel": "identical to the reference inside the 3-bead window by construction; see domain growth"}

# --- domain growth
def grow(W, n=400, reps=256, T=1500.0, dt=0.5, seed=0):
    g = np.random.default_rng(seed)
    m = np.zeros((reps, n), bool)
    nuc = slice(n // 2 - K // 2 - 2, n // 2 - K // 2 + 3)
    m[:, nuc] = True
    times, frac = [], []
    for step in range(int(T / dt)):
        D = m.astype(float) @ W.T
        gain = 1 - np.exp(-SPREAD * D * dt)
        loss = 1 - np.exp(-DECAY * dt)
        u = g.random(m.shape)
        m = np.where(m, u >= loss, u < gain)
        m[:, nuc] = True
        if step % 20 == 0:
            times.append(step * dt); frac.append(m.sum(1).mean())
    return np.array(times), np.array(frac), m.mean(0)


rules = {"reference (nucleosome contacts, |i-j| <= 9)": weights(400, "reference"), "engine rule (1/K)": weights(400, "engine"),
         "mean-field (engine x s)": weights(400, "engine", s_fit), "lumped kernel (bead neighbourhood)": weights(400, "kernel")}
col = ["#222222", "#e45756", "#4c78a8", "#b279a2"]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.5))
ax[0].plot(np.arange(1, 11), c[1:11], "o-", color="#222")
ax[0].axhline(1 / K, color="#e45756", ls="--", label="engine weight 1/K")
ax[0].set_xlabel("|i - j| (nucleosomes)"); ax[0].set_ylabel("contact probability (r < 1.5)")
ax[0].set_title("Within-bead donor weight"); ax[0].legend(fontsize=7)
for (name, W), cc in zip(rules.items(), col):
    t, f, prof = grow(W)
    ax[1].plot(t, f / 5, color=cc, label=name)
    ax[2].plot(np.arange(400) / K, prof, color=cc, lw=1)
ax[1].set_xlabel("reduced time"); ax[1].set_ylabel("marked nucleosomes / 5 (kb)"); ax[1].legend(fontsize=7)
ax[1].set_title("Domain growth from a nucleation bead")
ax[2].set_xlabel("bead (kb)"); ax[2].set_ylabel("P(site marked) at end"); ax[2].set_title("Final profile")
fig.savefig(os.path.join(out, "fig7-spreading.png"), dpi=160, bbox_inches="tight"); plt.close(fig)
json.dump({"contact_by_distance": c.tolist(), "meanfield_factor_s": float(s_fit),
           "relative_rmse_donor_count_unmarked_centre_sites": scores,
           "lookup_table_(n_own,n_neighbours)": {f"{k[0]},{k[1]}": float(v) for k, v in sorted(tab.items())}},
          open(os.path.join(out, "spreading-summary.json"), "w"), indent=1)
print("s =", round(float(s_fit), 3), scores)
