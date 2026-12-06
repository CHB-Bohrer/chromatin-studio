import json, sys
sys.path.insert(0, sys.argv[1])
from chromatin_studio.schema import jusuf2026_config, checked_config
from chromatin_studio.openmm_native import unsupported_features
c = jusuf2026_config(cohesin=False, ep_attraction=False); c['marks'] = []; c['chromatin']['initial_marks'] = []
c = checked_config(c)
print("unsupported:", unsupported_features(c))
print({k: c['chromatin'][k] for k in ('beads','bond_length','bond_k','persistence_length','repulsion','diffusion')}, c['simulation'])
json.dump(c, open(sys.argv[2], 'w'), indent=1)
