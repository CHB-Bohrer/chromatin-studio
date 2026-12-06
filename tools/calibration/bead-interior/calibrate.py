"""Four ways to set effective within-bead rates for a 1 kb bead of K = 5 nucleosome sites,
each scored against the nucleosome-resolution reference (run_reference.py output).

Calibrated quantities, per bead configuration c (site states 0 none / 1 unmodified / 2 H3K9me3):
  tau(c)   bead residence: first bond to last bond of a visit, rebinding inside the bead included
  kon(c)   arrival rate of a free reader from bulk (per unit search time)
  qb(c)    probability that a visit ends in bulk (else: transfer to a neighbouring bead)

Methods
  lookup     count-class table: pooled reference values per (n H3K9me3, n unmodified) class
  meanfield  the engine's sum rule (bead hazard = sum of site hazards) with rebinding
             p_in = lam*A/(1+lam*A), A = sum of site affinities; lam, alpha (kon = alpha*A),
             the intra-visit gap and the bulk-exit fraction fitted on homogeneous beads only
  surrogate  small neural network on the 15 one-hot site features (+ flank affinity),
             five-fold cross-validated (every prediction is out of sample)
  lumping    site-level Markov chain: after a release at site i the next bond is at site j with
             probability a_j w(|i-j|) / (1 + sum_k a_k w(|i-k|)) (else bulk); the kernel w(d) is
             fitted by maximum likelihood on all reference events, then the chain is lumped
             exactly onto the bead (fundamental matrix) for tau and qb; kon as in meanfield.
"""
import glob, itertools, json, math, os, sys
from collections import defaultdict

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(__file__))
from episodes import episodes, visits  # noqa: E402

K, GAP = 5, 1.0
AFF = np.array([0.0, 0.05, 1.0])
REL = np.array([0.0, 0.8, 0.5])
PATTERNS = np.array(list(itertools.product([0, 1, 2], repeat=K)))
PINDEX = {tuple(p): i for i, p in enumerate(PATTERNS)}


def load(path):
    z = np.load(path)
    L = z["lengths"]
    off = np.r_[0, np.cumsum(L)]
    return [dict(states=z["states"][r], bonds=z["bonds"][off[r]:off[r + 1]],
                 open=None if z["open_site"][r] < 0 else float(z["open_bind"][r]), t_end=float(z["t_end"]))
            for r in range(len(L))], bool(z["overflow"].any())


# ---------------------------------------------------------------- reference statistics
def pattern_reference(files):
    acc = defaultdict(lambda: dict(tau=[], arrivals=0, search=0.0, exits=[0, 0], bonds=[], dur=[], gaps=[]))
    events = []                                   # (states row, released site, next site or -1)
    for f in files:
        reps, over = load(f)
        assert not over, f
        for r in reps:
            st, b = r["states"], r["bonds"]
            key = PINDEX[tuple(st[K:2 * K])]
            v, search = visits(b, K, GAP, r["t_end"])
            a = acc[key]
            a["search"] += search
            for x in v:
                if x["bead"] != 1:
                    continue
                a["arrivals"] += x["origin"] == "bulk"
                a["tau"].append(x["end"] - x["start"])
                a["bonds"].append(x["bonds"])
                a["exits"][0 if x["exit"] == "bulk" else 1] += 1
            if len(b) > 1:
                nxt = np.r_[b[1:, 1] - b[:-1, 2]]
                same = (nxt < GAP)
                a["gaps"].extend(nxt[same & (b[:-1, 0] // K == 1) & (b[1:, 0] // K == 1)].tolist())
                j = np.where(same, b[1:, 0], -1).astype(int)
                events.append(np.column_stack([np.repeat(r_id(st), len(j)), b[:-1, 0].astype(int), j]))
    rows = {}
    for key, a in acc.items():
        t = np.array(a["tau"])
        n = len(t)
        rows[key] = dict(n=n, tau=t.mean() if n else np.nan, tau_se=t.std(ddof=1) / math.sqrt(n) if n > 1 else np.nan,
                         tau_cv=t.std() / t.mean() if n > 1 else np.nan,
                         kon=a["arrivals"] / a["search"] if a["search"] else np.nan,
                         kon_se=math.sqrt(max(a["arrivals"], 1)) / a["search"] if a["search"] else np.nan,
                         qb=a["exits"][0] / max(1, sum(a["exits"])), bonds=np.mean(a["bonds"]) if n else np.nan,
                         gap=np.mean(a["gaps"]) if a["gaps"] else np.nan, taus=t)
    return rows, np.concatenate(events) if events else np.zeros((0, 3), int)


_STATE_ROWS = {}


def r_id(st):
    key = tuple(int(v) for v in st)
    if key not in _STATE_ROWS:
        _STATE_ROWS[key] = len(_STATE_ROWS)
    return _STATE_ROWS[key]


def state_table():
    out = np.zeros((len(_STATE_ROWS), len(next(iter(_STATE_ROWS)))), int)
    for k, i in _STATE_ROWS.items():
        out[i] = k
    return out


# ---------------------------------------------------------------- methods
def inv(M):
    # numpy's LAPACK crashes beside torch in this environment (Windows delay-load 0xc06d007f); use torch's.
    return torch.linalg.inv(torch.as_tensor(np.asarray(M, dtype=float))).numpy()


def A_of(p):
    return AFF[np.asarray(p)].sum(axis=-1)


def dwell_of(p):
    p = np.asarray(p)
    a, k = AFF[p], np.where(REL[p] > 0, REL[p], 1)
    return (a / k).sum(-1) / np.maximum(a.sum(-1), 1e-12)


def lookup(ref):
    cls = defaultdict(lambda: [0.0, 0, 0.0, 0.0, 0.0, 0])
    for key, r in ref.items():
        p = PATTERNS[key]
        c = cls[(int((p == 2).sum()), int((p == 1).sum()))]
        if r["n"]:
            c[0] += r["tau"] * r["n"]; c[1] += r["n"]; c[4] += r["qb"] * r["n"]
        if not np.isnan(r["kon"]):
            c[2] += r["kon"]; c[5] += 1
    out = {}
    for key in ref:
        p = PATTERNS[key]
        c = cls[(int((p == 2).sum()), int((p == 1).sum()))]
        out[key] = dict(tau=c[0] / c[1] if c[1] else np.nan, kon=c[2] / c[5] if c[5] else np.nan,
                        qb=c[4] / c[1] if c[1] else np.nan)
    return out


def meanfield_params(ref):
    homo = [PINDEX[(2,) * K], PINDEX[(1,) * K]]
    gap = np.nanmean([ref[h]["gap"] for h in homo])
    # bonds per visit = 1 / (1 - p_in), p_in = lam A / (1 + lam A)  =>  bonds - 1 = lam A
    lam = np.mean([(ref[h]["bonds"] - 1) / A_of(PATTERNS[h]) for h in homo])
    alpha = ref[homo[0]]["kon"] / A_of(PATTERNS[homo[0]])
    qb = np.mean([ref[h]["qb"] for h in homo])
    return dict(lam=float(lam), alpha=float(alpha), gap=float(gap), qb=float(qb))


def meanfield(ref, m):
    out = {}
    for key in ref:
        p = PATTERNS[key]
        A = A_of(p)
        nb = 1 + m["lam"] * A
        out[key] = dict(tau=nb * dwell_of(p) + (nb - 1) * m["gap"] if A > 0 else np.nan,
                        kon=m["alpha"] * A, qb=m["qb"])
    return out


def features(p, flank_a=None):
    oh = np.eye(3)[np.asarray(p)].reshape(len(p), -1)
    sym = np.eye(3)[np.asarray(p)[:, ::-1]].reshape(len(p), -1)
    return oh, sym


def surrogate(ref, folds=5, seed=0, epochs=3000):
    keys = [k for k in ref if ref[k]["n"] >= 5 and not np.isnan(ref[k]["kon"]) and ref[k]["kon"] > 0]
    X = np.eye(3)[PATTERNS[keys]].reshape(len(keys), -1)
    Xr = np.eye(3)[PATTERNS[keys][:, ::-1]].reshape(len(keys), -1)   # mirror symmetry as augmentation
    Y = np.column_stack([np.log([ref[k]["tau"] for k in keys]), np.log([ref[k]["kon"] for k in keys]),
                         np.log(np.clip([ref[k]["qb"] for k in keys], 1e-3, 1 - 1e-3) /
                                (1 - np.clip([ref[k]["qb"] for k in keys], 1e-3, 1 - 1e-3)))])
    W = np.column_stack([np.minimum([ref[k]["n"] for k in keys], 400)] * 3).astype(float)
    W /= W.mean()
    mu, sd = Y.mean(0), Y.std(0)
    rng = np.random.default_rng(seed)
    fold = rng.permutation(len(keys)) % folds
    pred = np.zeros_like(Y)
    torch.manual_seed(seed)
    for f in range(folds):
        tr = fold != f
        xt = torch.tensor(np.concatenate([X[tr], Xr[tr]]), dtype=torch.float32)
        yt = torch.tensor(np.concatenate([(Y[tr] - mu) / sd] * 2), dtype=torch.float32)
        wt = torch.tensor(np.concatenate([W[tr]] * 2), dtype=torch.float32)
        ens = []
        for e in range(4):
            net = torch.nn.Sequential(torch.nn.Linear(15, 32), torch.nn.Tanh(), torch.nn.Linear(32, 32),
                                      torch.nn.Tanh(), torch.nn.Linear(32, 3))
            opt = torch.optim.Adam(net.parameters(), lr=3e-3, weight_decay=1e-4)
            for _ in range(epochs):
                opt.zero_grad()
                loss = (wt * (net(xt) - yt) ** 2).mean()
                loss.backward(); opt.step()
            with torch.no_grad():
                te = torch.tensor(X[~tr], dtype=torch.float32)
                ter = torch.tensor(Xr[~tr], dtype=torch.float32)
                ens.append(((net(te) + net(ter)) / 2).numpy())
        pred[~tr] = np.mean(ens, axis=0) * sd + mu
    out = {k: dict(tau=np.nan, kon=np.nan, qb=np.nan) for k in ref}
    for i, k in enumerate(keys):
        out[k] = dict(tau=float(np.exp(pred[i, 0])), kon=float(np.exp(pred[i, 1])),
                      qb=float(1 / (1 + np.exp(-pred[i, 2]))))
    return out


def fit_kernel(events, table, dmax=14, iters=400):
    """MLE of the site-to-site rebinding kernel w(d), d = 0..dmax (escape weight fixed at 1)."""
    st = torch.tensor(table[events[:, 0]], dtype=torch.long)
    i = torch.tensor(events[:, 1], dtype=torch.long)
    j = torch.tensor(events[:, 2], dtype=torch.long)
    n = st.shape[1]
    a = torch.tensor(AFF, dtype=torch.float64)[st]                         # (E, n)
    d = (torch.arange(n)[None, :] - i[:, None]).abs().clamp(max=dmax)      # (E, n)
    logw = torch.zeros(dmax + 1, dtype=torch.float64, requires_grad=True)
    opt = torch.optim.LBFGS([logw], max_iter=iters, line_search_fn="strong_wolfe")
    rebound = j >= 0
    jj = j.clamp(min=0)

    def nll():
        opt.zero_grad()
        w = torch.exp(logw)[d]
        num = a * w
        den = 1 + num.sum(1)
        ll = torch.where(rebound, torch.log(num[torch.arange(len(j)), jj].clamp(min=1e-300)), torch.zeros(1, dtype=torch.float64)) - torch.log(den)
        loss = -ll.mean()
        loss.backward()
        return loss
    opt.step(nll)
    return torch.exp(logw).detach().numpy()


def lump(chain_states, bead, w, gap, alpha):
    """Exact lumping of the site chain onto one bead: (tau, qb, kon, P(exit left), P(exit right))."""
    st = np.asarray(chain_states)
    n = len(st)
    a = AFF[st]
    dwell = np.where(REL[st] > 0, 1 / np.where(REL[st] > 0, REL[st], 1), 0)
    d = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :]).clip(max=len(w) - 1)
    num = a[None, :] * w[d]
    P = num / (1 + num.sum(1, keepdims=True))                              # P[i, j], bulk = 1 - row sum
    lo, hi = bead * K, (bead + 1) * K
    idx = [s for s in range(lo, hi) if a[s] > 0]
    if not idx:
        return dict(tau=np.nan, qb=np.nan, kon=0.0, left=0.0, right=0.0)
    Q = P[np.ix_(idx, idx)]
    N = inv(np.eye(len(idx)) - Q)
    pi0 = a[idx] / a[idx].sum()                                            # entry from bulk in proportion to affinity
    visits_per_site = pi0 @ N
    bonds = visits_per_site.sum()
    tau = visits_per_site @ dwell[idx] + (bonds - 1) * gap
    left = visits_per_site @ P[np.ix_(idx, list(range(0, lo)))].sum(1) if lo > 0 else 0.0
    right = visits_per_site @ P[np.ix_(idx, list(range(hi, n)))].sum(1) if hi < n else 0.0
    return dict(tau=float(tau), qb=float(1 - left - right), kon=float(alpha * a[idx].sum()),
                left=float(left), right=float(right), bonds=float(bonds))


def lumping(ref, w, gap, alpha, flank_draws=200, seed=1):
    rng = np.random.default_rng(seed)
    flank = rng.choice(3, size=(flank_draws, 2 * K), p=[0.2, 0.4, 0.4])   # the reference's flank law
    out = {}
    for key in ref:
        p = PATTERNS[key]
        if A_of(p) == 0:
            out[key] = dict(tau=np.nan, kon=0.0, qb=np.nan); continue
        rs = [lump(np.r_[f[:K], p, f[K:]], 1, w, gap, alpha) for f in flank]
        out[key] = dict(tau=np.mean([r["tau"] for r in rs]), kon=rs[0]["kon"], qb=np.mean([r["qb"] for r in rs]))
    return out


# ---------------------------------------------------------------- 12-mer arrays (Kilic) through a bead lattice
def array_beads(sites):
    """12 sites -> beads of 5,5,2(+3 empty)."""
    s = np.r_[sites, np.zeros((-len(sites)) % K, int)]
    return s.reshape(-1, K)


def lattice_array(beads, per, transfer_gap):
    """Mean episode residence and arrival rate of a bead chain from per-bead (tau, kon, qb).

    Transfers go to an existing neighbour in proportion to its summed affinity (shared rule)."""
    B = len(beads)
    r = per
    A = np.array([A_of(b) for b in beads])
    kon = np.array([x["kon"] if A[i] > 0 else 0.0 for i, x in enumerate(r)])
    if kon.sum() == 0:
        return np.nan, 0.0
    T = np.zeros((B, B))
    tau = np.zeros(B)
    for i, x in enumerate(r):
        if A[i] == 0:
            continue
        tau[i] = x["tau"]
        nb = [j for j in (i - 1, i + 1) if 0 <= j < B and A[j] > 0]
        if not nb:
            continue
        if "left" in x:                                     # lumping: explicit sides
            sides = {i - 1: x["left"], i + 1: x["right"]}
            for j in nb:
                T[i, j] = sides[j]
        else:
            tot = 1 - x["qb"]
            ref_side = 2.1                                  # mean flank-bead affinity in the calibration runs
            for j in nb:
                T[i, j] = min(tot / 2 * A[j] / ref_side, 0.999)
    N = inv(np.eye(B) - T)
    start = kon / kon.sum()
    v = start @ N
    return float(v @ tau + (v.sum() - 1) * transfer_gap), float(kon.sum())
