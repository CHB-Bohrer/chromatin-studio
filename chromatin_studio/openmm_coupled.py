"""Full model on one device: OpenMM mechanics, host chemistry at a reaction interval.

The NumPy engine evaluates every force on the host at every step, and the
polychrom adapter does the same while integrating on the device. Here every
mechanical term of the reference engine is an OpenMM force, so a block of
mechanics steps runs on the device without the host:

    backbone, IDR chains      0.5*k*(r-L)^2                    HarmonicBondForce
    bending                   kappa_i*(1-cos(theta_bond))      CustomAngleForce
    short-range pair terms    soft repulsion, mark-dependent   one CustomNonbondedForce
                              wells (sum or deepest),
                              attraction-mode wells with core,
                              uniform chromatin well
    reversible links          protein-chromatin and            one CustomNonbondedForce
                              protein-protein bonds, cohesin   ("pointer" parameters)
    confinement, envelope,    as in the reference engine       CustomExternalForce
    bodies, tethers

Chemistry (binding, marks, nucleosomes, cohesin, tethers, genes, RNA) is the
reference engine's own ``advance_reactions``, called on the host once every
``reaction_interval`` mechanics steps with that whole interval as its duration.
Afterwards only what changed is sent to the device: link pointers, mark
fractions, parked particles, bending stiffness, tether anchors.

Reversible links. OpenMM cannot change which particles a bond joins without
rebuilding the context, so links are a pair force: each particle carries its own
index and, in a few slots, the index, stiffness and rest length of a partner.
A pair interacts only when one points at the other. The pair force needs a
cutoff; it starts where a link's spring energy is ``link_energy`` kT (default
30, a Boltzmann factor of 1e-13). Every reaction step measures the longest
link: one beyond 80% of the cutoff (opposing springs can stretch a link far
beyond thermal lengths) makes the cutoff grow before the link can reach it,
and one found at or beyond the cutoff stops the run, so a spring is never
dropped silently.

What is the same as the NumPy engine: every force law (checked to rounding on
the Reference platform by tests/test_fast_engines.py), the Euler-Maruyama
update, the substep rule and the reaction rules. What differs: the noise comes
from OpenMM's random stream, so trajectories are statistically equivalent, not
identical; and with ``reaction_interval`` k > 1 the reactions see positions
every k steps and use hazards frozen over k*dt. k is a numerical parameter like
dt: compare a result against a smaller k before relying on it
(``tools/fast_engine/equivalence.py``). Reduced units; no physical clock.
"""

from __future__ import annotations

import numpy as np

from .coupled import (BlockSimulation, cohesin_table, exclusion_keys, fast_substeps, link_reach, link_slots,
                      link_table, state_fractions)
from .openmm_backend import BackendUnavailableError, validate_backend_options


def _openmm():
    try:
        import openmm as mm
        import openmm.unit as unit
    except Exception as exc:  # pragma: no cover - depends on environment
        raise BackendUnavailableError(f"The coupled backend requires OpenMM: {exc}") from exc
    return mm, unit


# --------------------------------------------------------------------------- system
def build_system(sim, *, link_energy=30.0, link_groups=False, reach=None):
    """Return (System, handles) reproducing every mechanical term of ``sim``.

    ``handles`` keeps the forces and the parameter tables last sent to them, so
    later updates touch only the particles that changed.
    """
    mm, _ = _openmm()
    n, nc = len(sim.positions), sim.n_chromatin
    chrom = sim.chrom
    system = mm.System()
    for _ in range(n):
        system.addParticle(1.0)      # mass is unused by the integrator
    handles = {"link_energy": float(link_energy)}

    # Permanent bonds: backbone and IDR chains.
    bonds = mm.HarmonicBondForce()
    for i in range(nc - 1):
        bonds.addBond(i, i + 1, float(sim.bond_length), float(chrom["bond_k"]))
    for a, b, k, length in sim.idr_bonds:
        bonds.addBond(int(a), int(b), float(length), float(k))
    bonds.setForceGroup(0)
    system.addForce(bonds)

    if nc >= 3:
        bending = mm.CustomAngleForce("kappa*(1+cos(theta))")
        bending.addPerAngleParameter("kappa")
        kappa = sim.local_persistence()[1:-1] / sim.bond_length
        for i in range(nc - 2):
            bending.addAngle(i, i + 1, i + 2, [float(kappa[i])])
        bending.setForceGroup(0)
        system.addForce(bending)
        handles["bending"] = bending
        handles["kappa"] = kappa.copy()

    # ---- short-range pair terms, one force and one neighbour list -------------------------
    eps = float(chrom.get("repulsion", 0))
    rules = [r for r in chrom.get("state_interactions", []) if float(r["strength"]) > 0]
    combination = chrom.get("state_interaction_combination", "deepest")
    attraction = getattr(sim, "_attraction", None)
    well = getattr(sim, "self_attraction", None)
    state_names = sorted({r["a"] for r in rules} | {r["b"] for r in rules})
    terms, definitions, cutoffs = [], [], []
    short = None
    if eps or rules or attraction is not None or well is not None:
        if eps:
            terms.append("live*bonded*step(sig-r)*0.5*eps*(1-(r/sig)^2)^2")
            cutoffs.append(2 * float(np.max(sim.radii)))
        if rules:
            wells = []
            for index, rule in enumerate(rules):
                a, b = state_names.index(rule["a"]), state_names.index(rule["b"])
                weight = (f"f{a}1*f{a}2" if a == b else
                          f"(f{a}1*f{b}2+f{b}1*f{a}2-f{a}1*f{b}2*f{b}1*f{a}2)")
                radius = float(rule["radius"])
                separation = float(rule.get("min_separation", 3)) - 0.5
                wells.append(f"(-{float(rule['strength'])!r}*{weight}*step({radius!r}-r)"
                             f"*step(abs(ek1-ek2)-{separation!r})*(1-(r/{radius!r})^2)^2)")
                cutoffs.append(radius)
            if combination == "sum":
                terms.append("(" + "+".join(wells) + ")")
            else:
                deepest = "0"
                for text in wells:
                    deepest = f"min({deepest},{text})"
                terms.append(deepest)
        if attraction is not None:
            terms.append("live*other*(-e*(1-u*u)^2 + select(e, step(sig-r)*(4*(x6*x6-x6)+1), 0))")
            definitions += ["x6=(sig/max(r, 0.5*sig))^6/2",
                            "u=min(max((r-sig)/(sqrt(rc2)-sig), 0), 1)",
                            "e=eps_table(s1,s2)", "rc2=rc2_table(s1,s2)",
                            "other=1-step(0.5-abs(mol1-mol2))"]
            cutoffs.append(float(attraction["cutoff"]))
        if well is not None:
            terms.append("chrom1*chrom2*bonded*(-weps*(1-w*w)^2)")
            definitions.append("w=min(max((r-wsig)/(wrc-wsig), 0), 1)")
            cutoffs.append(float(well["cutoff"]))
        definitions += ["sig=radius1+radius2", "live=live1*live2", "bonded=step(abs(ek1-ek2)-1.5)"]
        short = mm.CustomNonbondedForce("+".join(terms) + "; " + "; ".join(definitions))
        short.addGlobalParameter("eps", eps)
        if well is not None:
            short.addGlobalParameter("weps", float(well["eps"]))
            short.addGlobalParameter("wsig", float(well["sigma"]))
            short.addGlobalParameter("wrc", float(well["cutoff"]))
        names = ["radius", "live", "ek", "chrom", "s", "mol"] + [f"f{i}" for i in range(len(state_names))]
        for name in names:
            short.addPerParticleParameter(name)
        if attraction is not None:
            size = len(attraction["names"]) + 1
            eps_table, rc2_table = np.zeros((size, size)), np.ones((size, size))
            eps_table[1:, 1:] = attraction["eps"]
            rc2_table[1:, 1:] = attraction["rc2"]
            short.addTabulatedFunction("eps_table", mm.Discrete2DFunction(size, size, eps_table.ravel(order="F").tolist()))
            short.addTabulatedFunction("rc2_table", mm.Discrete2DFunction(size, size, rc2_table.ravel(order="F").tolist()))
        table = short_table(sim, state_names)
        for row in table:
            short.addParticle(row.tolist())
        short.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
        short.setCutoffDistance(float(max(cutoffs)))
        short.setForceGroup(1)
        system.addForce(short)
        handles.update(short=short, short_table=table, short_cutoff=float(max(cutoffs)))
    handles["state_names"] = state_names

    # ---- reversible links ---------------------------------------------------------------
    slots = link_slots(sim)
    reach, cohesin_reach = link_reach(sim, link_energy) if reach is None else reach
    if slots and reach > 0:
        pieces = []
        for s in range(slots):
            pieces.append(f"step(0.5-abs(lp{s}1-pid2))*0.5*lk{s}1*(r-lr{s}1)^2")
            pieces.append(f"step(0.5-abs(lp{s}2-pid1))*0.5*lk{s}2*(r-lr{s}2)^2")
        links = mm.CustomNonbondedForce("+".join(pieces))
        links.addPerParticleParameter("pid")
        for s in range(slots):
            for name in ("lp", "lk", "lr"):
                links.addPerParticleParameter(f"{name}{s}")
        table = link_table(sim, slots)
        for index, row in enumerate(table):
            links.addParticle([float(index)] + row.tolist())
        links.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
        links.setCutoffDistance(float(reach))
        proteins = [int(p["index"]) for p in sim.protein_particles]
        grouped = bool(link_groups) and len(proteins) * 4 <= n
        if grouped:
            links.addInteractionGroup(proteins, list(range(n)))     # every such link has a protein end
        links.setForceGroup(2)
        system.addForce(links)
        handles.update(links=links, link_table=table, link_slots=slots, link_reach=float(reach),
                       link_groups=bool(grouped))
    if cohesin_reach > 0:
        cohesin = mm.CustomNonbondedForce(
            "step(0.5-abs(cp1-cid2))*0.5*ck1*(r-cr1)^2+step(0.5-abs(cp2-cid1))*0.5*ck2*(r-cr2)^2")
        for name in ("cid", "cp", "ck", "cr"):
            cohesin.addPerParticleParameter(name)
        table = cohesin_table(sim)
        for index, row in enumerate(table):
            cohesin.addParticle([float(index)] + row.tolist())
        cohesin.setNonbondedMethod(mm.CustomNonbondedForce.CutoffNonPeriodic)
        cohesin.setCutoffDistance(float(cohesin_reach))
        cohesin.setForceGroup(3)
        system.addForce(cohesin)
        handles.update(cohesin=cohesin, cohesin_table=table, cohesin_reach=float(cohesin_reach))

    # ---- one-body terms -----------------------------------------------------------------
    if sim.confinement_stiffness > 0:
        # The tiny offset keeps the radial derivative finite at the origin.
        wall = mm.CustomExternalForce("step(rr-R)*0.5*kc*(rr-R)^2; rr=sqrt(x*x+y*y+z*z+1e-30)")
        wall.addGlobalParameter("R", float(sim.radius))
        wall.addGlobalParameter("kc", float(sim.confinement_stiffness))
        for i in range(n):
            wall.addParticle(i, [])
        wall.setForceGroup(0)
        system.addForce(wall)
    if sim.nucleus is not None and sim.nucleus.stiffness > 0:
        cx, cy, cz = (float(v) for v in sim.nucleus.center)
        ax, ay, az = (float(v) for v in sim.nucleus.radii)
        envelope = mm.CustomExternalForce(
            "step(rho-1)*0.5*nk*u2*(1-1/rho)^2; "
            f"rho=sqrt((ux/{ax!r})^2+(uy/{ay!r})^2+(uz/{az!r})^2+1e-30); u2=ux*ux+uy*uy+uz*uz; "
            f"ux=x-({cx!r}); uy=y-({cy!r}); uz=z-({cz!r})")
        envelope.addGlobalParameter("nk", float(sim.nucleus.stiffness))
        for i in range(n):
            envelope.addParticle(i, [])
        envelope.setForceGroup(0)
        system.addForce(envelope)
    for body, affinity in zip(sim.bodies, sim._body_affinities):
        bx, by, bz = (float(v) for v in body["center"])
        scale2 = float(body["radius"]) ** 2
        field = mm.CustomExternalForce(
            f"-aff*exp(-0.5*((x-({bx!r}))^2+(y-({by!r}))^2+(z-({bz!r}))^2)/{scale2!r})")
        field.addPerParticleParameter("aff")
        for i in np.flatnonzero(affinity):
            field.addParticle(int(i), [float(affinity[i])])
        field.setForceGroup(0)
        system.addForce(field)
    if sim.nucleus is not None and sim._tether_owner:
        tether = mm.CustomExternalForce(
            "0.5*tk*(sqrt((x-tx)^2+(y-ty)^2+(z-tz)^2+1e-30)-trest)^2")
        for name in ("tk", "trest", "tx", "ty", "tz"):
            tether.addPerParticleParameter(name)
        beads = sorted(sim._tether_owner)
        table = tether_table(sim, beads)
        for bead, row in zip(beads, table):
            tether.addParticle(int(bead), row.tolist())
        tether.setForceGroup(0)
        system.addForce(tether)
        handles.update(tether=tether, tether_beads=beads, tether_table=table)
    if sim.holds:
        hold = mm.CustomExternalForce(
            "0.5*hk*step(d-hr)*(d-hr)^2; d=sqrt((x-hx)^2+(y-hy)^2+(z-hz)^2+1e-30)")
        for name in ("hk", "hr", "hx", "hy", "hz"):
            hold.addPerParticleParameter(name)
        for h in sim.holds:
            hold.addParticle(int(h["bead"]), [h["stiffness"], h["radius"], *h["center"]])
        hold.setForceGroup(0)
        system.addForce(hold)
    return system, handles


def short_table(sim, state_names):
    """Per-particle parameters of the short-range force, in its declared order."""
    n, nc = len(sim.positions), sim.n_chromatin
    table = np.zeros((n, 6 + len(state_names)))
    table[:, 0] = sim.radii
    table[:, 1] = 1.0 - sim.pooled
    table[:, 2] = exclusion_keys(sim)
    table[:nc, 3] = 1.0
    table[:, 5] = -1.0
    attraction = getattr(sim, "_attraction", None)
    if attraction is not None:
        participating = np.zeros(n, dtype=bool)
        participating[attraction["particles"]] = True
        table[participating, 4] = attraction["species"][participating] + 1
    for particle in sim.protein_particles:
        table[particle["index"], 5] = particle["molecule"]
    if state_names:
        fractions = state_fractions(sim)
        for column, name in enumerate(state_names):
            table[:nc, 6 + column] = fractions[name]
    return table


def tether_table(sim, beads):
    table = np.zeros((len(beads), 5))
    row = {bead: i for i, bead in enumerate(beads)}
    for tether in sim.tethers:
        spec = sim.tether_specs[tether["tether"]]
        table[row[tether["bead"]]] = (float(spec.get("spring_k", 2.0)), float(spec.get("rest_length", 0.5)),
                                      *[float(v) for v in tether["anchor"]])
    return table


# --------------------------------------------------------------------------- simulation
class CoupledSimulation(BlockSimulation):
    """Reference chemistry on the host, all mechanics on one OpenMM device.

    ``reaction_interval`` is the number of mechanics steps between reaction
    steps (default: ``coupled.suggest_reaction_interval``). ``noise_seed``
    seeds OpenMM's Gaussian stream only; the initial state and the reaction
    stream follow the model seed. ``link_groups`` restricts the link force to
    pairs that involve a protein particle (an OpenMM interaction group):
    "auto" uses it on the CPU and Reference platforms when there are few
    proteins, where it is much cheaper; True or False force the choice.
    """

    engine_name = "openmm-coupled"

    def __init__(self, config, *, platform="CUDA", device_index=None, precision="mixed",
                 reaction_interval=None, noise_seed=None, threads=None, link_energy=30.0,
                 link_groups="auto", _state=None):
        from .engine import Simulation

        self._options = {"platform": platform, "device_index": device_index, "precision": precision,
                         "threads": threads, "link_energy": float(link_energy), "link_groups": link_groups,
                         "noise_seed": noise_seed}
        requested = validate_backend_options(platform=platform, device_index=device_index, precision=precision)
        mm, unit = _openmm()
        sim = Simulation(config) if _state is None else _state["sim"]
        self._init_block(sim, reaction_interval, _state)
        self._lot = self._parking_lot(len(sim.positions))
        if link_groups == "auto":
            link_groups = requested["platform"] in ("CPU", "Reference")
        self.cutoff_growths = 0 if _state is None else int(_state.get("cutoff_growths", 0))
        self.system, self._handles = build_system(sim, link_energy=link_energy, link_groups=bool(link_groups),
                                                  reach=None if _state is None else _state.get("reach"))
        self.substeps = fast_substeps(sim) if _state is None else int(_state["substeps"])
        sim.last_substeps = self.substeps
        integrator = mm.CustomIntegrator(sim.dt / self.substeps)
        integrator.addGlobalVariable("thermal_energy", 1.0)
        integrator.addPerDofVariable("mobility", 0.0)
        integrator.addUpdateContextState()
        integrator.addComputePerDof("x", "x + dt*mobility*f + sqrt(2*thermal_energy*mobility*dt)*gaussian")
        seed = int(sim.config.get("seed", 1)) if noise_seed is None else int(noise_seed)
        self._noise_seed = seed
        integrator.setRandomNumberSeed((seed + self.cutoff_growths) % (2**31 - 2) + 1)
        try:
            device = mm.Platform.getPlatformByName(requested["platform"])
            properties = {}
            if requested["platform"] in ("CUDA", "OpenCL"):
                properties["Precision"] = requested["precision"]
                if requested["device_index"] is not None:
                    properties["DeviceIndex"] = requested["device_index"]
            if "DeterministicForces" in device.getPropertyNames():
                properties["DeterministicForces"] = "true"     # a resumed run then repeats exactly
            if threads is not None and "Threads" in device.getPropertyNames():
                properties["Threads"] = str(int(threads))
            self.context = mm.Context(self.system, integrator, device, properties)
        except Exception as exc:
            raise BackendUnavailableError(
                f"OpenMM could not initialize platform {requested['platform']}: {exc}. "
                "No fallback engine was selected.") from exc
        self.integrator = integrator
        self._unit = unit
        self._send_positions()
        self._send_mobility()
        if _state is not None and _state.get("device") is not None:
            self.context.loadCheckpoint(_state["device"])
            self.integrator.setStepSize(sim.dt / self.substeps)
        actual = self.context.getPlatform()
        if actual.getName() != requested["platform"]:
            raise BackendUnavailableError(f"requested {requested['platform']}, got {actual.getName()}")
        props = {name: actual.getPropertyValue(self.context, name) for name in actual.getPropertyNames()}
        sim.engine = self.engine_name
        sim.backend_metadata = {
            "requested_platform": requested["platform"], "platform": actual.getName(),
            "requested_precision": requested["precision"], "precision": props.get("Precision"),
            "device_index": props.get("DeviceIndex"), "device_name": props.get("DeviceName"),
            "context_properties": props, "integration_substeps": self.substeps,
            "reaction_interval_steps": self.reaction_interval,
            "link_cutoff": self._handles.get("link_reach"), "cohesin_link_cutoff": self._handles.get("cohesin_reach"),
            "link_energy_kT": float(link_energy),
            "link_interaction_group": bool(self._handles.get("link_groups")),
            "short_range_cutoff": self._handles.get("short_cutoff"),
            "capabilities": {"integration": "OpenMM device", "mechanical_forces": "OpenMM device",
                             "reactions": f"host, every {self.reaction_interval} steps",
                             "rna_diffusion": "host, in the reaction step",
                             "host_device_transfer": "positions down and changed parameters up once per reaction step",
                             "native_gpu_forces": True, "physical_time_calibrated": False}}
        note = (f"Coupled OpenMM engine ({actual.getName()}): all forces and integration on the device; reactions on "
                f"the host every {self.reaction_interval} step(s) with hazards frozen over that interval. "
                "Statistically equivalent to the NumPy engine, not trajectory-identical. Reduced units.")
        if note not in sim.warnings:
            sim.warnings.append(note)

    # ------------------------------------------------------------------ device <-> host
    @staticmethod
    def _parking_lot(n):
        """Distinct resting places for parked particles (the host keeps them at the origin).

        Parked particles do not move or interact, but two particles at the same
        point make a pair kernel divide by zero, so each gets its own point.
        """
        index = np.arange(n)
        return 0.01 * np.column_stack([index % 16, (index // 16) % 16, index // 256]).astype(float)

    def _send_positions(self):
        sim = self._sim
        positions = sim.positions.copy()
        if sim.pooled.any():
            positions[sim.pooled] = self._lot[sim.pooled]
        self.context.setPositions(positions * self._unit.nanometer)
        self._host_positions = sim.positions.copy()

    def _send_mobility(self):
        d = self._sim.diffusion
        self.integrator.setPerDofVariableByName("mobility", np.repeat(d[:, None], 3, axis=1))
        self._mobility = d.copy()

    def _advance(self, steps):
        self.integrator.step(int(steps) * self.substeps)

    def _pull(self):
        sim = self._sim
        state = self.context.getState(getPositions=True)
        positions = np.asarray(state.getPositions(asNumpy=True).value_in_unit(self._unit.nanometer), dtype=float)
        if sim.pooled.any():
            positions[sim.pooled] = 0.0
        sim.validate_positions(positions)
        sim.positions[:] = positions
        self._host_positions = positions.copy()
        self._check_links()

    def _update_table(self, force, key, new, particles=None):
        """Send the changed rows of a per-particle table."""
        old = self._handles[key]
        changed = np.flatnonzero(np.any(old != new, axis=1))
        if not changed.size:
            return
        for row in changed:
            if key in ("link_table", "cohesin_table"):
                force.setParticleParameters(int(row), [float(row)] + new[row].tolist())
            elif key == "tether_table":
                force.setParticleParameters(int(row), int(particles[row]), new[row].tolist())
            else:
                force.setParticleParameters(int(row), new[row].tolist())
        force.updateParametersInContext(self.context)
        self._handles[key] = new

    def _push(self):
        """Send whatever the reaction step changed, and choose the next substep count."""
        sim, h = self._sim, self._handles
        if "links" in h:
            self._update_table(h["links"], "link_table", link_table(sim, h["link_slots"]))
        if "cohesin" in h:
            self._update_table(h["cohesin"], "cohesin_table", cohesin_table(sim))
        if "short" in h:
            self._update_table(h["short"], "short_table", short_table(sim, h["state_names"]))
        if "bending" in h:
            kappa = sim.local_persistence()[1:-1] / sim.bond_length
            changed = np.flatnonzero(kappa != h["kappa"])
            if changed.size:
                for i in changed:
                    h["bending"].setAngleParameters(int(i), int(i), int(i) + 1, int(i) + 2, [float(kappa[i])])
                h["bending"].updateParametersInContext(self.context)
                h["kappa"] = kappa.copy()
        if "tether" in h:
            self._update_table(h["tether"], "tether_table", tether_table(sim, h["tether_beads"]),
                               particles=h["tether_beads"])
        if not np.array_equal(sim.positions, self._host_positions):
            self._send_positions()              # a molecule was parked or released from a pool
        if not np.array_equal(sim.diffusion, self._mobility):
            self._send_mobility()
        substeps = fast_substeps(sim)
        if substeps != self.substeps:
            self.substeps = substeps
            self.integrator.setStepSize(sim.dt / substeps)
        sim.last_substeps = substeps

    link_headroom = 0.8      # a link longer than this share of its cutoff makes the cutoff grow

    def _check_links(self):
        """Keep every link spring inside its pair cutoff; stop if one was already outside."""
        sim, h = self._sim, self._handles
        checks = []
        if "links" in h and sim.bindings:
            checks.append(("links", "link_reach", [(bond["a"], bond["b"]) for bond in sim.bindings if bond["k"]]))
        if "cohesin" in h and sim.cohesin:
            checks.append(("cohesin", "cohesin_reach", [tuple(pair) for pair in sim.cohesin]))
        grown = False
        for force, key, pairs in checks:
            if not pairs:
                continue
            pairs = np.asarray(pairs, dtype=int)
            delta = sim.positions[pairs[:, 0]] - sim.positions[pairs[:, 1]]
            longest = float(np.sqrt(np.max(np.einsum("ij,ij->i", delta, delta))))
            reach = h[key]
            if longest >= reach:
                raise FloatingPointError(
                    f"A link stretched to {longest:.2f}, beyond the device link cutoff {reach:.2f}, within one "
                    f"reaction interval; its spring was not applied. Use a smaller reaction_interval or a larger "
                    f"link_energy (currently {h['link_energy']:g} kT).")
            if longest >= self.link_headroom * reach:
                h[key] = 1.5 * reach
                h[force].setCutoffDistance(h[key])
                grown = True
        if grown:
            # A new cutoff needs a new context. Positions carry over; the noise stream restarts
            # from a new seed so that no stretch of random numbers is used twice.
            self.cutoff_growths += 1
            self.integrator.setRandomNumberSeed((self._noise_seed + self.cutoff_growths) % (2**31 - 2) + 1)
            self.context.reinitialize(preserveState=True)
            self._send_positions()
            self._send_mobility()
            self.integrator.setStepSize(sim.dt / self.substeps)
            sim.backend_metadata.update(link_cutoff=h.get("link_reach"), cohesin_link_cutoff=h.get("cohesin_reach"),
                                        link_cutoff_growths=self.cutoff_growths)

    # ------------------------------------------------------------------ inspection and restart
    def device_forces_and_energy(self):
        """Forces and energy evaluated by OpenMM at the current device state."""
        unit = self._unit
        state = self.context.getState(getForces=True, getEnergy=True)
        forces = state.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        return np.asarray(forces, dtype=float), float(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))

    def set_positions(self, positions):
        self._sim.positions[:] = np.asarray(positions, dtype=float)
        self._send_positions()

    def resync(self):
        """Send the host state to the device after the host state was edited directly."""
        self._send_positions()
        self._push()

    def checkpoint_state(self):
        """Everything needed to continue: host state, block counters and the device state.

        The device part is OpenMM's own checkpoint (positions and its random
        stream). It can be loaded only on the same platform, device type and
        OpenMM version.
        """
        if self._pending:
            self._pull()
        return {**self._block_state(), "sim": self._sim, "options": dict(self._options),
                "reach": (self._handles.get("link_reach", 0.0), self._handles.get("cohesin_reach", 0.0)),
                "cutoff_growths": self.cutoff_growths, "device": self.context.createCheckpoint()}

    @classmethod
    def from_checkpoint_state(cls, state, **overrides):
        options = {**state["options"], **overrides}
        return cls(state["sim"].config, _state=state, reaction_interval=state["reaction_interval"], **options)
