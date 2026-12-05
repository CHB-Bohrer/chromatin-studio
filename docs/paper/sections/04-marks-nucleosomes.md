<!--
Section: Histone marks, nucleosomes and remodelers
Update when: mark writing/erasing/spreading, nucleosome turnover, sliding, or remodeler recruitment changes.
Code: chromatin_studio/engine.py (_advance_marks, _advance_nucleosomes, _advance_nucleosome_sliding,
      _nucleosome_rates, _remodeling_targets, _clear_vacant_marks).
Sources: CONTRACT.md (marks, nucleosomes, remodelers), README.md "Nucleosome occupancy, TF access and mechanics".
-->

# Histone marks, nucleosomes and remodelers

::: {.box}
**Short version.** Each 1 kb bead holds five nucleosome sites. Every site has its own occupied/vacant flag and its own on/off flags for histone marks, so a bead can be partly marked and partly open. Bound proteins write or erase marks on the site they hold; marks can also spread from nearby nucleosomes. Nucleosomes can be evicted and reassembled, and remodelers can slide them to a neighbouring empty site, across bead boundaries too. Losing a nucleosome wipes its marks. Bead-level effects (stiffness, attraction, gene switches) depend on how many of the bead's nucleosomes are in each state.
:::

## Marks

A **mark** is a yes/no flag on each nucleosome site (for example H3K27ac or H3K9me3). With five sites per bead, a bead's mark level is the fraction of its sites that carry the mark, from 0 to 1 in steps of 0.2. Marks are independent; nothing makes two marks mutually exclusive unless you build that in. Each mark can change by three routes:

- **Writing** by a bound protein whose species has `writer_mark` set, at its `catalytic_rate`, on the site it is bound to. A coactivator recruited by a bound transcription factor writes at that factor's bead, its rate shared equally over the bead's five sites (Section 7).
- **Erasing** by a bound protein with `eraser_mark` set, plus a background `decay_rate`.
- **Spreading** (optional): an unmarked site gains the mark at rate `spread_rate` times the number of marked nucleosomes nearby, counted in nucleosome equivalents. Each bead within `contact_radius` in 3D contributes its marked fraction, and the other sites of the same bead count the same way, since they are always within 1 kb. With one site per bead this is the original count of marked neighbouring beads. This is a phenomenological rule **[Assumption: the weighting is to be calibrated against the 200 bp reference]**; set it to zero to study only enzyme-driven marking.

For each site, the total "on" hazard $w$ and "off" hazard $e$ are added up, and the flag is updated with the exact two-state probability over the step:
$$P(\text{flip}) = \frac{h}{w + e}\left(1 - e^{-(w+e)\Delta t}\right),$$
where $h = e$ if the site is marked and $h = w$ if it is not.

## Nucleosome occupancy

When enabled, each of a bead's five **nucleosome sites** is either occupied or vacant. This is a coarse state on a fixed piece of DNA: there is no wrapped DNA geometry, no histone identity, and an implicit unlimited pool of free histones. Occupancy matters in four ways:

1. Proteins can prefer or avoid occupied sites, both for binding and for release (Section 3).
2. Occupied and vacant sites can have different bending stiffness. A bead's stiffness factor is the average over its sites, weighted by the occupied fraction.
3. Marks can only exist on occupied sites. Eviction clears them, and a reassembled nucleosome starts unmarked.
4. Polymerases can move more slowly through occupied sites and can evict them (Section 7).

Each site switches with an eviction hazard $E$ (background, plus a share of any remodeler bound to its bead, plus a polymerase passing over that site) and a reassembly hazard $A$. The engine samples the exact two-state endpoint over each step. It also tracks whether an occupied site was evicted **and** refilled within the same step, so the marks are still wiped in that case.

![**Background nucleosome turnover against the exact two-state answer.** Starting from all sites occupied, the occupied fraction relaxes to $A/(E+A)$ with rate $E + A$. Points: engine (8 replicas × 4,000 sites, eviction 0.02, reassembly 0.06). Dashed: closed form. All 5 checked times agree within 0.4%. Study `nucleosome_turnover`, rerun for this document.](figures/val-turnover.svg){#fig:turnover width=78%}

## Does it work?

Nucleosome turnover is checked in the figure above: the occupied fraction follows the exact two-state curve at every checked time. Marks are checked the same way: with only background decay at rate $d$, the marked fraction must fall as $e^{-dt}$, and it does.

![**Mark decay follows the exact exponential.** 8 replicas × 2,000 beads, decay rate 0.05, frozen coordinates (`extra_checks.py`). Error bars are smaller than the markers.](figures/val-marks.svg){#fig:marks width=62%}

Writing by bound enzymes, spreading and sliding are covered by unit tests (`tests/test_engine.py`, `tests/test_live_nucleosomes.py`) but not yet by a quantitative analysis with a figure.

## Remodelers

A protein species can carry three remodeling rates, all zero by default:

- `nucleosome_eviction_rate`: adds to $E$ at the bead it is bound to, shared equally over the bead's five sites so the remodeler's total rate is the same at any number of sites per bead **[Assumption]**.
- `nucleosome_reassembly_rate`: adds to $A$ there, shared the same way.
- `nucleosome_sliding_rate`: moves an occupied nucleosome on its bead, or on the site just outside either end, one site into an adjacent vacant site, which can be on the next bead. The marks move with the nucleosome, and the total number of nucleosomes stays the same.

A remodeler acts either because it is bound to chromatin directly or because it is recruited by a bound transcription factor. Each molecule counts once per bead. Sliding events are drawn one by one with exponential waiting times within each step. There is no ATP cycle and no motor mechanics; these are effective rates.

## Inside a 1 kb bead: how the two levels talk

The setting `nucleosomes_per_bead` (1 to 16; 5 in the 1 kb model, for a repeat of about 200 bp) gives every bead its interior. The rules that connect the nucleosome sites to the 3D bead are few and explicit (figure in Section 1):

| Bead-level quantity | Computed from the sites |
|---|---|
| Binding hazard of a nearby protein | Sum of the site hazards; the bond is made to one site |
| Release of a bound protein | The bound site's occupancy and marks |
| Mark-dependent attraction between beads | Well depth × marked fraction of each bead (Section 2) |
| Bending stiffness | Occupied-fraction-weighted average of the occupied and vacant values |
| Gene switches that need a mark at the promoter | The mark on any site of the promoter bead |
| Polymerase speed and eviction | The site under the polymerase |

With one site per bead these rules reduce exactly to the earlier per-bead rules, and old models give the same trajectory for the same seed (checked for every preset, `tests/test_bead_interior.py`).

Each rule is either an identity (a bond knows its site) or a coarse-graining assumption (the attraction weight, the spreading weight, the shared remodeler rate). The assumptions are what the calibration of Section 11 has to fix, by running the same question in the 200 bp reference, where every nucleosome is its own bead, and choosing the 1 kb settings that reproduce it.

**Is it expensive?** No. The sites are small arrays (10,000 sites for 2 Mb). On one CPU core, the default 2 Mb model takes 24.9 ms per step with one site per bead, 27.5 ms with five and 29.0 ms with ten; the reaction part grows from 4.5 to 6.1 and 7.8 ms, while the 3D motion (about 21 ms) does not change. Five sites per bead therefore cost about 10% more per step, against five times as many beads, and about 5 times the CPU per cohesin lifetime in the resolution study of Section 10, for a 200 bp chain. Timing from `tools/bead_interior_cost.py`, 300 steps each, cloud CPU, 2026-12-05.
