import json, sys, time
sys.path.insert(0, sys.argv[1])
t0 = time.perf_counter()
from chromatin_studio.openmm_native import NativePolymerSimulation
model = json.load(open(sys.argv[2]))
sim = NativePolymerSimulation(model, platform="CUDA", precision="mixed")
print(f"init (reference conformation + OpenMM context) {time.perf_counter()-t0:.1f} s", sim.backend_metadata.get('platform'), "substeps", sim.substeps, flush=True)
sim.step(500)
end = time.perf_counter() + float(sys.argv[3]); n = 0; t = time.perf_counter()
while time.perf_counter() < end:
    sim.step(1000); n += 1000
_ = sim.positions; el = time.perf_counter() - t
print(f"{n} steps in {el:.1f} s: {n/el:,.0f} steps/s", flush=True)
