# Design sketch: coarse beads with an explicit nucleosome lattice

Status: proposal (2026-11-25). Nothing here is implemented yet except the 200 bp reference clock it relies on.

## Why

At one nucleosome per bead, one second of real time costs about 10⁸ integration steps (see the 200 bp clock in [PROJECT_STATUS.md](PROJECT_STATUS.md)). Hours of biological time are out of reach at that resolution on one GPU. Mechanics at 1–10 kb per bead are cheap: on the provisional 10 kb clock an hour is about 9 million steps, or tens of GPU minutes for a bare 2,000-bead chain. Binding kinetics, however, depend on nucleosome arrangement at 200 bp resolution. The proposal is therefore to keep the arrangement explicit and the mechanics coarse.

## Structure

1. **Coarse polymer.** Each bead represents `bp_per_bead` (1–10 kb). Its mechanics and clock are calibrated against the 200 bp reference model, not chosen independently. The clocks must agree where both models describe the same motion: the coarse bead's MSD should match the centre-of-mass MSD of the corresponding block of the 200 bp model over the overlapping lags.
2. **Sub-bead lattice.** Each coarse bead owns an ordered list of sites. A site is a nucleosome position or a linker/motif position, and it carries occupancy (nucleosome present or not), marks and a motif class. Nucleosome eviction, reassembly, sliding and remodeling act on these sites. This generalizes the existing per-bead occupancy model to sub-bead resolution.
3. **Two-stage binding.** A protein first encounters the coarse bead in 3D, using the existing capture hazards and the coarse clock. The bead's lattice then resolves the event: which sites are exposed, whether a nucleosome blocks the motif (Donovan-style access), and the site-specific affinity and release. Acceptance and site choice use the lattice state at that moment.
4. **Consistency in both directions.**
   - When a protein binds a coarse bead, it occupies one specific site, with a footprint of several sites. Unbinding frees exactly that site.
   - Nucleosome changes inside the bead feed back. Reassembly can be blocked by a bound factor, or can evict it if that rule is enabled. Eviction exposes sites.
   - The coarse bead's capture hazard is computed from its current lattice, so the 3D layer never accepts a bond the lattice cannot host.
5. **Bound factors stay 3D handles.** A site-bound protein remains a particle tethered to its coarse bead. Other species can bind it (cofactors, bridges, condensate proteins, cohesin loaders), and those bonds act on the coarse polymer as forces today do. A bound factor is thus both a lattice occupant and a mechanical handle.
6. **Occlusion.** On the lattice, one factor per site plus a footprint, so neighbours are occluded explicitly. In 3D, crowding stays at the coarse level (soft repulsion between particles), as now.

## Calibration order

1. 200 bp reference: length from geometry, density from the measured constraint radius, time from nucleosome MSD. This is the current provisional fit.
2. Coarse clocks (1 kb, 10 kb): fit coarse mechanics so that statics R(s) and the block centre-of-mass MSD match the 200 bp reference, then check against Fbn2 (10 kb) as an independent test.
3. Lattice kinetics: site affinities and release from single-molecule data (Donovan et al., Chen et al., Kilic et al.), now in seconds that agree across scales.

## What would be achievable

[Estimate] With a native GPU bare-polymer step at about 7,000 steps/s for 2,000 beads, a 10 kb model covers an hour of biological time in roughly 20–30 minutes of compute, before reactions are added. Reactions currently run on the host. The lattice updates are cheap 1D operations, but host-side encounter searches every step would dominate. Reaching hours with many proteins also needs event-driven or batched encounter detection on the device. A 1 kb model costs roughly 10–100× more per biological second than 10 kb, depending on how its clock scales. The 200 bp model remains a reference for seconds-scale questions only.

## Open questions

- Coarse resolution: 1 kb (five nucleosomes, close to the binding scale) or 10 kb (cheap, matches Fbn2).
- Whether the sub-bead lattice needs internal geometry, such as sites near the bead surface being more accessible, or only order and occupancy.
- How a bound factor's tether length depends on its site within the bead.
