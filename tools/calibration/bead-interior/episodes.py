"""Bond logs -> bead visits, array episodes and site-to-site rebinding events.

Conventions (shared with the hp1_mark_density study): two bonds of one reader
separated by an unbound gap shorter than ``merge_gap`` belong to one episode
(rebinding faster than a camera frame stays in one spot); a longer gap is a
return to bulk. Sites are grouped into 1 kb beads of K consecutive sites.
"""
import numpy as np


def visits(bonds, k, merge_gap, t_end):
    """Bead visits of one replica.

    A visit is a maximal run of consecutive bonds on sites of one bead, each
    joined to the previous one by a gap < merge_gap. It starts from bulk (the
    previous bond ended >= merge_gap earlier, or there is none) or by transfer
    from another bead (gap < merge_gap). It ends in bulk, in a transfer to
    another bead, or open (censored at t_end, dropped). Returns a list of dicts
    and the bulk search time (unbound time beyond the first merge_gap after
    each return to bulk), the time at risk of a bulk arrival.
    """
    out, search = [], 0.0
    if len(bonds) == 0:
        return out, t_end
    site = bonds[:, 0].astype(int)
    tb, tu = bonds[:, 1], bonds[:, 2]
    bead = site // k
    search += tb[0]
    i, n = 0, len(bonds)
    origin = "bulk"
    while i < n:
        j = i
        while j + 1 < n and bead[j + 1] == bead[i] and tb[j + 1] - tu[j] < merge_gap:
            j += 1
        if j + 1 < n:
            gap = tb[j + 1] - tu[j]
            if gap < merge_gap:
                exit_, side = "transfer", int(np.sign(bead[j + 1] - bead[i]))
            else:
                exit_, side = "bulk", 0
                search += gap - merge_gap
        else:
            gap = t_end - tu[j]
            exit_, side = ("bulk", 0) if gap >= merge_gap else ("open", 0)
            if gap >= merge_gap:
                search += gap - merge_gap
        if exit_ != "open":
            out.append({"bead": int(bead[i]), "origin": origin, "start": float(tb[i]), "end": float(tu[j]),
                        "bonds": j - i + 1, "exit": exit_, "side": side, "first_site": int(site[i]),
                        "gap_after": float(gap) if exit_ == "transfer" else None})
        origin = "transfer" if exit_ == "transfer" else "bulk"
        i = j + 1
    return out, search


def rebind_events(bonds, merge_gap):
    """(released site, next site or -1 for bulk, gap) for every bond but censored last ones."""
    site, tb, tu = bonds[:, 0].astype(int), bonds[:, 1], bonds[:, 2]
    ev = []
    for i in range(len(bonds) - 1):
        gap = tb[i + 1] - tu[i]
        ev.append((site[i], site[i + 1] if gap < merge_gap else -1, gap))
    return ev


def episodes(bonds, merge_gap, open_bind, start, end):
    """Array-level episodes (the hp1_mark_density.merge_episodes rule)."""
    eps = []
    for _, b, u in bonds:
        if eps and b - eps[-1][1] < merge_gap:
            eps[-1][1] = u
        else:
            eps.append([b, u])
    starts, complete = [e[0] for e in eps], eps
    if open_bind is not None:
        if eps and open_bind - eps[-1][1] < merge_gap:
            complete = eps[:-1]
        else:
            starts.append(open_bind)
    search, prev = 0.0, None
    for idx, began in enumerate(starts):
        search += began - (start if prev is None else prev + merge_gap)
        prev = eps[idx][1] if idx < len(eps) else None
    if open_bind is None:
        search += max(0.0, end - (eps[-1][1] + merge_gap if eps else start))
    return [e[1] - e[0] for e in complete], len(starts), search, len(bonds)
