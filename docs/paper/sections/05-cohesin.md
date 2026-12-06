<!--
Section: Cohesin loop extrusion
Update when: cohesin loading, stepping, barriers, collisions or unloading change.
Code: chromatin_studio/engine.py (_advance_cohesin, _load_cohesin, _leg_stalls), components/cohesin_extrusion.py, components/fbn2_cohesin.py,
      components/resolution_jusuf2026.py, schema.py (barriers, jusuf2026_config).
Sources: CONTRACT.md "cohesin", docs/PROJECT_STATUS.md logic review notes.
-->

# Cohesin and loop extrusion

::: {.box}
**Short version.** Each cohesin is a pair of "legs" on the chain, joined by a spring. Both legs step outward, growing a loop, until they hit a barrier (such as a CTCF site) or another cohesin. Cohesin falls off at a set rate and immediately reloads somewhere random.
:::

A cohesin starts on two adjacent free beads. In each step, each leg takes a Poisson-distributed number of steps outward with mean `step_rate` $\times\,\Delta t$, so a loop with both legs free grows at $2 \times$ `step_rate` beads per unit time. A leg stops when:

- the bead it is on has a **barrier** facing its direction (`left`, `right` or `both`), as for a convergent CTCF site, and the barrier captures it (below);
- the next bead is held by another cohesin leg;
- it reaches the end of the chain.

The two legs are connected by a spring (`spring_k`) that pulls the two loop anchors together in 3D, so extrusion compacts the chain mechanically. Each cohesin unloads with hazard `off_rate`; the mean residence is $1/k_\text{off}$.

**Choices worth knowing.**

- By default barriers are perfect walls. An optional `stall_probability` makes them leaky in the way of the Jusuf et al. (2026) model: a leg that reaches the site draws once, and a captured leg stays until the cohesin unloads; otherwise it passes. A barrier never releases a captured leg on its own. Barriers at probability 1 draw no random number, so older models replay exactly.
- An unloaded cohesin reloads at once, so the number of bound cohesins is constant. There is no separate loading rate, because the model has none to set it from.
- Cohesin affects transcription only through 3D contacts. There is no direct "cohesin makes the gene fire faster" rule.


## Does it work?

![**Cohesin follows its configured rates.** Each point is the engine's value divided by the closed-form expectation (1 = exact); grey boxes show the accepted window. The two physical-unit rows are input-matched: the rates were set from measured values (0.5 kb/s, 22 min), so they confirm the unit conversion only. Study `cohesin_extrusion`, rerun on 2026-11-26 at one nucleosome per bead (8 replicas × 1,000 residences on 4,000 beads of 200 bp), with rates converted through the provisional 200 bp clock (Section 11). Loop size at unloading is not tested at this resolution: the expected 660 kb loop is close to the 800 kb chain, so most residences reach a chain end.](figures/val-cohesin.svg){#fig:cohesin width=88%}

The loop at unloading is slightly smaller than predicted (65.3 against 67 beads) because residences that hit the chain ends are excluded; the check allows for this. In 8 replicas no leg ever crossed a blocking barrier.

**Reproducing a published extrusion model.** With the CTCF layout and capture probabilities of Jusuf et al. (2026) on three tandem 2 Mb units at 1 kb, the probability that both anchors of each of 13 CTCF pairs are held by connected cohesin legs differs from the source model's own simulated values by 0.004 on average (for example 0.164 against 0.185 for their strongest loop). Placing the same layout on 200 bp beads changes these probabilities by 0.004 on average. Study `resolution_jusuf2026`, lattice cases; this compares two simulations, not a measurement. The parameter mapping is in `docs/JUSUF2026.md`.

