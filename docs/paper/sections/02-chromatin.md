<!--
Section: Chromatin as a polymer, and how particles move
Update when: any force term, the integrator, or the confinement changes.
Code: chromatin_studio/engine.py (_mechanics, _brownian_move, integration_substeps, local_persistence, _self_attraction_force),
      chromatin_studio/chromatin_contacts.py, chromatin_studio/neighbors.py, chromatin_studio/stability.py.
Sources: README.md "Dynamics and reaction semantics", "Protein preferences and chromatin attraction".
-->

# Chromatin as a polymer

::: {.box}
**Short version.** Chromatin is a chain of 1 kb beads joined by springs. The chain resists bending, beads push each other away softly, and beads whose nucleosomes carry chosen marks attract each other in proportion to how many marked nucleosomes they hold. Every particle is kept inside a sphere: nothing stops it at the boundary, but a spring-like force pushes it back once it crosses (a "soft wall"). All particles move by overdamped Brownian motion.
:::

## The chain

The chromatin is $N$ beads in a row. Neighbours are joined by a harmonic spring with stiffness $k_b$ (`bond_k`) and rest length $b$ (`bond_length`):
$$U_\text{bond} = \tfrac{1}{2} k_b \,(r_{i,i+1} - b)^2 .$$
In the 1 kb model the spring is the one Jusuf et al. (2026) use, $k_b = 200\,k_BT/b^2$. With that stiffness a bond's length fluctuates by about $\sqrt{k_BT/k_b} \approx 7\%$ of its rest length: the bonds behave almost like fixed links, but no rigid constraint is needed in the integrator.

## Bending stiffness

Each set of three neighbouring beads has a bending energy
$$U_\text{bend} = \kappa_i \,(1 - \cos\theta_i), \qquad \kappa_i = \frac{\ell_p \, m_i}{b},$$
where $\theta_i$ is the angle between consecutive bonds and $\ell_p$ is the setting `persistence_length`. The local factor $m_i$ lets other mechanisms change stiffness: a transcribed gene can be made stiffer or softer while a polymerase is on it, and occupied and vacant nucleosome sites can have different stiffness. With no such couplings $m_i = 1$.

One subtlety: on a chain of discrete beads, the persistence length you actually **measure** is shorter than the setting. The exact relation is
$$\ell_p^\text{realised} = \frac{-b}{\ln\!\big(\coth k - 1/k\big)}, \qquad k = \ell_p / b .$$
The polymer check in Section 10 confirms this.

## Soft repulsion

Beads that overlap push apart with a smooth, bounded energy
$$U_\text{rep} = \tfrac{\varepsilon}{2}\left(1 - \frac{r^2}{\sigma^2}\right)^2 \quad (r < \sigma),$$
where $\sigma$ is the sum of the two radii. Because the energy is finite at $r = 0$ (3 $k_BT$ in the 1 kb model, the value Jusuf et al. use), two chain segments can occasionally pass through each other. This is a known simplification: the model does not preserve knots or entanglements. Stronger repulsion would fix that if a question needs it.

## Mark-dependent attraction

You can add rules of the form "beads with mark A attract beads with mark B". Each rule is a smooth well of depth $\epsilon$ and range $R$:
$$U_\text{attr}(r) = -\epsilon \left(1 - \frac{r^2}{R^2}\right)^2 \quad (r < R).$$
Pairs closer than a minimum distance along the chain (default 3 beads) are skipped so that the rule acts between distant parts of the chain.

**Scaling with the bead's contents.** A 1 kb bead holds five nucleosomes, and only some of them may carry the mark. Each well is therefore multiplied by a weight $w$ built from the fraction $f$ of each bead's nucleosome sites that carry the mark: $w = f_A(i)\,f_A(j)$ for a rule between beads $i$ and $j$ on the same mark, and the probability that either orientation matches for a rule between two marks. A fully marked pair feels the full depth $\epsilon$; a pair with half of each bead marked feels a quarter of it; unmarked beads feel nothing. This product is the simplest mean-field way to coarse-grain nucleosome–nucleosome attraction into a bead–bead attraction **[Assumption]**, and its overall scale has to be calibrated against the 200 bp reference model (Section 11).

**Several rules on one pair add up.** If two rules apply to one pair (for example H3K9me3–H3K9me3 and H3K27me3–H3K27me3 on beads that carry both), their wells add, as independent attractions do. This is the rule in the 1 kb model (`state_interaction_combination = "sum"`). Earlier models used only the deepest well, so that two rules describing the same contact would not be counted twice. That rule is kept only so that models saved before this change replay exactly; it is used when the setting is absent.

Because marks change during a run, the energy landscape changes too. This is a deliberate, non-equilibrium coupling and not a claim that a mark is itself a force.

**How deep a well may be.** The soft core is bounded and the well is wider than the core. If the well is too deep, a group of mutually attracting beads has no limiting density: every extra bead in the group lowers the energy more than the cores can push back, so a large group packs ever more densely as it grows, with its beads overlapping, and its contacts then reflect the soft core, not chromatin. For one well the limit is where the volume integral of core plus well changes sign,
$$\epsilon^{*} = \frac{\varepsilon}{2}\left(\frac{\sigma}{R}\right)^{3},$$
which is 0.89 $k_BT$ for the 1 kb model at $R = 1.5$ and 0.38 $k_BT$ at $R = 2$ (0.73 $k_BT$ at $R = 1.5$ for the 200 bp presets). Wells that act on the same pair add their integrals. The limit was seen directly in the calibration chains of Section 11: stable just below it, collapsed above it. A few beads above the limit form a tight cluster, not a collapsing phase, so the number of beads that carry the state matters. The engine and the model check now report every state whose wells are above the limit, with that number (`chromatin_studio/stability.py`; `python -m chromatin_studio.stability` lists every preset). The check is static: it changes no force and no default, and it does not include attraction mediated by bound proteins.

What it finds in the supplied models (2026-12-25):

- Every mark attraction in a preset is below the limit: H3K9me3 0.5 $k_BT$ in `coarse_1kb` is 56% of it, in the 200 bp presets 69%; H3K27me3 0.3 $k_BT$ is 41%.
- The enhancer–promoter stickiness of the Jusuf et al. (2026) model, as it is written here (4.8 $k_BT$ at $R = 2$, about 3 $k_BT$ at contact), is 12.8 times the limit. It sits on 11 beads in `jusuf2026_1kb` and `coarse_1kb`. For two beads this is a bond of 3 $k_BT$ at 0.8 bead diameters, as intended. For many it is not bounded by the cores: the lowest-energy arrangement of all 11 is one cluster inside the volume of a single bead (154 $k_BT$ below separated beads). Whether such a hub forms in a run has not been tested. The value is kept, because it is the published model's. **[Unverified]** whether the source model has the same property.

## Uniform nucleosome attraction (optional)

Real chromatin compacts partly because nucleosomes stick to each other. The optional setting `self_attraction` adds the same weak well between every pair of non-neighbouring chromatin beads, regardless of marks:
$$U_\text{self}(r) = -\epsilon \,\big(1-u^2\big)^2, \qquad u = \min\!\Big(\max\!\Big(\tfrac{r-b}{r_c-b},0\Big),1\Big),$$
with depth $\epsilon$ (`strength`) and cutoff $r_c$ (`range` times the bond length $b$). The well is flat at $-\epsilon$ when beads touch and fades smoothly to zero at $r_c$. It is off by default, runs on the GPU backend too (forces agree with the CPU engine to $10^{-12}$), and has **not yet been fitted**. Fitting it needs measured distances versus genomic separation (Section 11). Because this well is flat inside contact, its limit is low: 0.33 $k_BT$ for the 1 kb model and 0.44 $k_BT$ for the 200 bp presets at the default range of 1.5 (same criterion as above). No result in this paper uses it.

## Confinement

All particles are kept inside a sphere of radius $R_c$ by a soft harmonic wall:
$$U_\text{wall} = \tfrac{1}{2} k_w \,(|\mathbf{x}| - R_c)^2 \quad (|\mathbf{x}| > R_c).$$
"Soft" means the wall is a force, not a hard boundary: a particle can step a little past $R_c$ and is then pulled back, harder the further it goes. This keeps the integrator smooth. It stands for the chromosome territory. In the 1 kb model the sphere is sized so that the chain fills 30% of its volume, the density Jusuf et al. use, and the wall is gentle ($k_w = 1$). An optional larger nuclear envelope is described in Section 6.

![**The pair energies used by the model**, in reduced units with the 1 kb model's values. Soft repulsion peaks at 3 $k_BT$ at full overlap, so chains can cross. The attraction well is optional and only acts between beads whose nucleosomes carry chosen marks; with half of each bead's nucleosomes marked it is a quarter as deep (dashed). The wall is zero inside the sphere and rises gently outside.](figures/fig-potentials.svg){#fig:potentials width=100%}

## How particles move

Every particle (chromatin, protein and released RNA) moves by the overdamped Langevin equation, integrated with the Euler–Maruyama method:
$$\mathbf{x}(t + \Delta t) = \mathbf{x}(t) + D\,\mathbf{F}\,\Delta t + \sqrt{2 D \Delta t}\;\boldsymbol{\xi}, \qquad \boldsymbol{\xi} \sim \mathcal{N}(0, 1).$$
Here $D$ is the particle's diffusion coefficient and $\mathbf{F}$ the total force. There is no inertia and no hydrodynamic coupling between particles.

To keep this stable, the engine looks at the stiffest force acting on each particle and, if needed, splits one step into several smaller sub-steps so that $D \cdot \text{stiffness} \cdot \Delta t_\text{sub} \le 0.35$. This is a safety net against blow-ups, not a guarantee of accuracy. If more than 1,000 sub-steps would be needed the engine refuses and asks for a smaller time step. If coordinates ever become non-finite or fly far outside the wall, the engine stops with an error instead of clipping them.

**How often does this happen?** Rarely, and it should stay rare: frequent sub-stepping means the chosen $\Delta t$ is too large for the forces. Measured on 2026-12-05 (`tools/bead_interior_cost.py`), every preset needs one sub-step (none) except two calibration references: the multivalent-assembly preset needs 2, and the phase-separation preset needs 50 because of the steep core between attracting proteins. Neither is a 1 kb model; the phase-separation case should get a smaller $\Delta t$ before it is used again. Over 300 steps of the default 1 kb model no step was split.

## Does it work?

Three analyses test the polymer and the integrator against exact answers.

**Brownian motion.** Free particles and a Rouse chain (beads joined by springs, nothing else) are started in equilibrium and their mean-square displacement (MSD) is compared with the exact discrete-time solution. All 14 checks pass, including the slow $t^{1/2}$ growth of a chain bead's MSD at intermediate times and the reduced motion of looped segments.

![**Particle and chain motion match the exact solution.** A free particle's MSD grows as $6Dt$; a bead inside a chain grows more slowly (sub-diffusion) until the whole chain moves; the chain's centre of mass diffuses $N$ times slower. Points: engine (192 chains of 64 beads). Dashed: exact. Source: `python -m chromatin_studio.benchmarks`, rerun for this document.](figures/val-rouse.svg){#fig:rouse width=70%}

**Ideal-chain statistics.** With bending and repulsion switched off, bond directions are independent, so the mean-square distance between two beads must grow exactly as $\langle R^2(s) \rangle = s \langle b^2 \rangle$, and the probability that two beads touch must fall as $s^{-3/2}$, the classic result for an ideal polymer. Both hold: the fitted contact exponent is −1.50 against the expected −3/2. Short separations sit about 1–2% below the line; this is the expected small time-step bias of the Euler–Maruyama method, which slightly inflates the shortest bond fluctuations, and it is inside the acceptance rule (5% or 3 standard errors).

![**An ideal chain behaves like an ideal chain.** Left: mean-square distance against separation along the chain. Right: contact probability, with the Gaussian prediction and the $s^{-3/2}$ slope. 4 replicas of a 64-bead chain, 200,000 steps each (`docs/paper/analysis/extra_checks.py`).](figures/val-ideal-chain.svg){#fig:ideal width=100%}

**[Preliminary]** for the two results below: the ideal-chain run has 4 replicas and its largest deviation (6.7% against 5% allowed) passed only through the allowance for noise; in the bending run 3 of the 4 checks are inconclusive, because the persistence length (47.9 ± 3.6 nm in the run drawn here) cannot tell the discrete-chain prediction of 45.6 nm from 50 nm. The neighbouring-bond cosine is the one check with the precision to fail.

**Bending stiffness.** A chain of 48 beads of 25 bp, with the bending modulus set for 50 nm, should have bond directions that lose memory along the chain exactly as the discrete worm-like chain predicts. All 4 checks pass. The neighbouring-bond cosine is 0.827 against the exact 0.830 (0.3% low, probably because the bonds are slightly soft). The persistence length measured from the decay is 47.9 ± 3.6 nm, consistent with the discrete-chain prediction of 45.6 nm and inside DNA's 45–53 nm range, but too noisy to tell those two apart. The whole-chain mean-square end-to-end distance (541 ± 50 against 472) passes only through its large error, because it is the slowest quantity to average. This run used 1.5 million steps per replica instead of the study's standard 6 million; the longer run on the Windows machine gave the same picture (47.2 ± 1.7 nm). Note the setting is a bending modulus: 5.88 bonds gives 45.6 nm at this resolution, and 6.40 bonds would give 50 nm.

![**Bending stiffness gives the expected worm-like chain.** Left: average cosine between bonds against their distance along the chain, with the exact discrete prediction (dashed) and DNA's 45–53 nm persistence length (grey). Right: mean-square distance between beads against the exact discrete worm-like chain. Study `polymer_wlc`.](figures/val-wlc.svg){#fig:wlc width=100%}
