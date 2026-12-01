"""Bare 70,000-bead jusuf2026 chain (35 tandem 2 Mb units) in the source's sphere (density 0.3, R ~ 38.2)."""
import json, sys, time, math
sys.path.insert(0, sys.argv[1])
from chromatin_studio.schema import jusuf2026_config, checked_config, validate_config
from chromatin_studio.openmm_native import unsupported_features
c = jusuf2026_config(0, 70000, cohesin=False, ep_attraction=False)
c['marks'] = []; c['chromatin']['initial_marks'] = []; c['chromatin']['barriers'] = []
c['name'] = 'Jusuf 2026 bare polymer, 70,000 beads (35 x 2 Mb) at 1 kb, source sphere'
c = checked_config(c)
print("unsupported:", unsupported_features(c))
print("R", c['simulation']['confinement_radius'], "expected", (3*70000/(4*math.pi*0.3))**(1/3))
print({k: c['chromatin'][k] for k in ('beads','bond_length','bond_k','persistence_length','repulsion','diffusion')}, c['simulation'])
print([w for w in validate_config(c)['warnings'] if 'Large' in w])
json.dump(c, open(sys.argv[2], 'w'), indent=1)
if len(sys.argv) > 3:
    from chromatin_studio.engine import Simulation
    t = time.time(); sim = Simulation(c); print("reference init s", round(time.time()-t,1), "substeps", sim.integration_substeps())
    import numpy as np
    x = sim.positions; print("max radius", float(np.max(np.linalg.norm(x, axis=1))), "bond mean", float(np.mean(np.linalg.norm(np.diff(x,axis=0),axis=1))))
    t = time.time(); e = sim.potential_energy(); f = sim.get_forces(); print("host energy+forces s", round(time.time()-t,1), e)
