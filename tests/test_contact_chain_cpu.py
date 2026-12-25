"""The CPU contact-calibration chain (tools/calibration/contacts/chain_cpu.py) against a dense reference."""
import os
import sys

import importlib.util
import tempfile
import unittest

import numpy as np

HAS_NUMBA = importlib.util.find_spec("numba") is not None
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "calibration", "contacts"))
if HAS_NUMBA:
    import chain_cpu  # noqa: E402
    import chain_params  # noqa: E402

PARAMS = dict(bond_length=0.85, bond_k=45.0, persistence=-1.2, repulsion=8.0, sigma=0.85, confinement_k=30.0,
              diffusion=0.08, well_radius=1.25, min_sep=3, group=5, nm_per_unit=12.94, nucleosomes_per_monomer=1)
TABLE = np.array([[0.0, 0.0, -0.3], [0.0, 0.8, 0.2], [-0.3, 0.2, 1.5]])


def dense_forces(x, cls, table, p, radius):
    """The model as written in chain_gpu.py's docstring, with every pair evaluated."""
    n = len(x)
    f = np.zeros_like(x)
    d = x[1:] - x[:-1]
    L = np.linalg.norm(d, axis=1, keepdims=True)
    fb = p["bond_k"] * (L - p["bond_length"]) / L * d
    f[:-1] += fb
    f[1:] -= fb
    kappa = p["persistence"] / p["bond_length"]
    u = d / L
    a, b = u[:-1], u[1:]
    c = (a * b).sum(1, keepdims=True)
    ga = -kappa / L[:-1] * (b - c * a)
    gb = -kappa / L[1:] * (a - c * b)
    f[:-2] += ga
    f[1:-1] += gb - ga
    f[2:] -= gb
    for i in range(n):
        for j in range(i + 2, n):
            dx = x[i] - x[j]
            r2 = dx @ dx
            coef = 0.0
            if r2 < p["sigma"] ** 2:
                coef += 2 * p["repulsion"] / p["sigma"] ** 2 * (1 - r2 / p["sigma"] ** 2)
            R2 = p["well_radius"] ** 2
            if r2 < R2 and j - i >= p["min_sep"]:
                coef -= 4 / R2 * table[cls[i], cls[j]] * (1 - r2 / R2)
            f[i] += coef * dx
            f[j] -= coef * dx
    rad = np.linalg.norm(x, axis=1, keepdims=True)
    f -= p["confinement_k"] * np.clip(rad - radius, 0, None) / rad * x
    return f


def make_chain(seed=3, n=150, replicas=2, radius=3.0):
    rng = np.random.default_rng(seed)
    cls = rng.integers(0, 3, (replicas, n))
    chain = chain_cpu.Chain(cls, TABLE, PARAMS, radius, dt=0.0125, seed=seed)
    chain.x += 0.05 * rng.standard_normal(chain.x.shape)
    return chain



@unittest.skipUnless(HAS_NUMBA, "numba is not installed (requirements-fast.txt)")
class ContactChainCpu(unittest.TestCase):
    def test_forces_match_dense_reference(self):
        chain = make_chain()
        got = chain.forces()
        for b in range(chain.B):
            want = dense_forces(chain.x[b], chain.cls[b], TABLE, PARAMS, chain.radius)
            assert np.abs(got[b] - want).max() < 1e-9 * max(1.0, np.abs(want).max())


    def test_neighbour_list_is_complete(self):
        chain = make_chain(seed=5, n=300, replicas=1, radius=3.5)
        x = chain.x[0]
        cut = 1.7
        pairs = np.empty((len(x) * 64, 2), dtype=np.int64)
        m = chain_cpu._build_pairs(x, cut, pairs)
        got = {tuple(p) for p in pairs[:m]}
        d = np.linalg.norm(x[:, None] - x[None], axis=2)
        i, j = np.nonzero(np.triu(d < cut, 2))
        assert got == set(zip(i.tolist(), j.tolist()))


    def test_run_is_reproducible_and_keeps_bonds(self):
        out = []
        for _ in range(2):
            chain = make_chain(seed=7)
            chain.step(200, max_force=50.0)
            chain.step(800)
            out.append(chain.x.copy())
            mean, longest = chain.bond_stats()
            assert 0.8 < mean < 0.95 and longest < 1.6
        assert np.array_equal(out[0], out[1])


    def test_sampler_counts_contacts(self):
        cls = np.zeros((1, 20), dtype=int)
        params = dict(PARAMS, group=5)
        chain = chain_cpu.Chain(cls, np.zeros((1, 1)), params, 5.0, dt=0.0125, seed=1)
        res = chain_cpu.run(chain, warmup_steps=200, production_steps=400, sample_every=100,
                            cutoffs_nm=(20.0, 1000.0), log=lambda m: None)
        P = res["counts"].sum(0) / res["samples"].sum()
        assert P.shape == (2, 1, 4, 4)
        assert np.allclose(P[1], 1.0)                      # every bead pair is within 1 um
        assert np.allclose(P[0], np.swapaxes(P[0], -1, -2)) and np.allclose(np.diagonal(P[0, 0]), 1.0)
        assert res["mean_sq_distance"][0, 0, 3] > res["mean_sq_distance"][0, 0, 1] > 0


    def test_run_continues_from_checkpoint(self):
        """An interrupted run continues from its saved state and finishes with every sample taken."""
        params = dict(chain_params.COARSE)
        kwargs = dict(warmup_steps=400, production_steps=2000, sample_every=100, cutoffs_nm=(32.0,), log=lambda m: None)

        def chain():
            return chain_cpu.Chain(np.zeros((2, 40), dtype=int), np.zeros((1, 1)), params, 4.0, dt=0.008, seed=3)

        whole = chain_cpu.run(chain(), **kwargs)
        per_bead = 2 * np.triu(whole["counts"].sum(0)[0], 1).sum(axis=(1, 2)) / whole["samples"].sum() / 40
        assert np.allclose(whole["contact_series"].mean(0), per_bead)           # the series is the contacts per bead

        path = os.path.join(tempfile.mkdtemp(), "checkpoint.npz")

        class Stop(Exception):
            pass

        def interrupt(message):
            if "sample 8/20" in message:
                raise Stop

        with self.assertRaises(Stop):
            chain_cpu.run(chain(), **dict(kwargs, log=interrupt), checkpoint=path, checkpoint_s=0.0)
        messages = []
        rest = chain_cpu.run(chain(), **dict(kwargs, log=messages.append), checkpoint=path, checkpoint_s=0.0)
        assert any("continued from" in m for m in messages)
        assert rest["samples"].sum() == 20
        assert np.array_equal(rest["contact_series"][:7], whole["contact_series"][:7])     # same trajectory up to the stop
        assert (rest["contact_series"][7:] > 0).all()
        with self.assertRaises(ValueError):                                         # a checkpoint of another run is refused
            chain_cpu.run(chain(), **dict(kwargs, production_steps=3000), checkpoint=path)


if __name__ == "__main__":
    unittest.main()
