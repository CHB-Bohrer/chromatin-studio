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


@unittest.skipUnless(HAS_NUMBA, "numba not installed")
class TwoKindsOfStart(unittest.TestCase):
    """Companion cases of the research-grade standard start replicas from two kinds of starting walk."""

    def chain(self, start, B=6, seed=3):
        return chain_cpu.Chain(np.zeros((B, 150), dtype=int), np.zeros((1, 1)), dict(PARAMS, group=5), 6.0, dt=0.0125, seed=seed,
                               start_fraction=start)

    def test_one_value_per_replica_and_unchanged_single_start(self):
        single, same = self.chain(0.85), self.chain([0.85] * 6)
        np.testing.assert_array_equal(single.x, same.x)                    # earlier runs start exactly as before
        np.testing.assert_array_equal(single.rng_state, same.rng_state)
        mixed = self.chain([0.85, 0.85, 0.85, 1.3, 1.3, 1.3])
        reach = np.linalg.norm(mixed.x, axis=-1).max(1) / mixed.radius
        self.assertTrue((reach[:3] <= 0.85 + 1e-9).all() and (reach[3:] > 0.85).all() and (reach[3:] <= 1.3 + 1e-9).all())
        with self.assertRaises(ValueError):
            self.chain([0.85, 1.3])

    def test_mixed_starts_have_their_own_saved_state_and_series(self):
        import polymer_match
        self.assertEqual(polymer_match.replica_starts([0.85, 1.3], 8).tolist(), [0.85] * 4 + [1.3] * 4)
        with self.assertRaises(ValueError):
            polymer_match.replica_starts([0.85, 1.3], 7)
        fn = lambda x: polymer_match.headline(x, 5, PARAMS["nm_per_unit"], 32.0)
        with tempfile.TemporaryDirectory() as tmp:
            ck = os.path.join(tmp, "ck.npz")
            kw = dict(warmup_steps=400, production_steps=1200, sample_every=200, cutoffs_nm=(32.0,), log=lambda m: None, checkpoint=ck)
            res = chain_cpu.run(self.chain([0.85] * 3 + [1.3] * 3), series_fn=fn, **kw)
            self.assertEqual(res["observable_series"].shape, (6, 6, len(polymer_match.headline_names(30))))
            # the stored series is the same quantity the run accumulates: mean square distance at 1 kb
            k = polymer_match.headline_names(30).index("R2 1 kb")
            direct = np.array([np.diagonal(res["mean_sq_distance"][b], 1).mean() for b in range(6)]) * PARAMS["nm_per_unit"] ** 2
            np.testing.assert_allclose(res["observable_series"][:, :, k].mean(0), direct, rtol=1e-5)
            with self.assertRaises(ValueError):                             # one kind of start cannot continue a mixed run
                chain_cpu.run(self.chain(0.85), series_fn=fn, **kw)
            old = dict(kw, checkpoint=os.path.join(tmp, "old.npz"))
            chain_cpu.run(self.chain(0.85, seed=4), **old)                  # saved without the series, as before this change
            with self.assertRaises(ValueError):
                chain_cpu.run(self.chain(0.85, seed=4), series_fn=fn, **old)


class CompanionChecks(unittest.TestCase):
    """polymer_grade.companion_checks: a half-step or doubled case must be equilibrated in itself."""

    def model(self, shift=0.0, starts=(0.85, 1.3), trend=0.0, seed=0):
        rng = np.random.default_rng(seed)
        B, bins, seps = 8, [[2, 2], [3, 3], [4, 5]], [1, 2, 3]
        names = ["P 2 kb", "P 3 kb", "P 4-5 kb", "R2 1 kb", "R2 2 kb", "R2 3 kb"]
        base = np.array([0.5, 0.25, 0.12, 450.0, 1000.0, 1700.0])
        fam = np.repeat([0.0, 1.0], B // 2)
        blocks = base * (1 + 0.01 * rng.standard_normal((B, 40, 6)) + shift * fam[:, None, None]
                         + trend * np.linspace(-1, 1, 40)[None, :, None])
        first = base * (1 + 0.02 * rng.standard_normal((B, 6)) + 0.5 * fam[:, None])
        first[:, 3] = base[3]                                               # the bond length starts the same in both families
        P = np.stack([blocks[:, :20, :3].mean(1), blocks[:, 20:, :3].mean(1)])
        return dict(replica=dict(bins_kb=bins, r2_separations_kb=seps, r2_nm2=blocks[:, :, 3:].mean(1).tolist(),
                                 P={"32.0": P.tolist()}, start_fraction=np.repeat(list(starts), B // len(starts)).tolist(),
                                 headline=names, first_sample=first.tolist(), block_means=blocks.tolist()))

    def setUp(self):
        import polymer_grade
        self.grade = polymer_grade

    def test_equilibrated_companion_passes_and_reports_what_began_apart(self):
        c = self.grade.companion_checks(self.model(), 5, "32.0")
        self.assertTrue(c["equilibrated"], c["failed"])
        self.assertEqual(c["replicas_per_start"], [4, 4])
        self.assertNotIn("R2 1 kb", c["begin_apart"])                       # begins together: not testable by the start comparison
        self.assertIn("R2 3 kb", c["tested"])
        self.assertLessEqual(c["observables"]["R2 3 kb"]["power"], 0.5)

    def test_families_that_end_apart_fail(self):
        c = self.grade.companion_checks(self.model(shift=0.05), 5, "32.0")
        self.assertFalse(c["equilibrated"])
        self.assertGreater(c["start_z"], c["start_limit"][1])
        self.assertTrue(c["ends_apart"])

    def test_drifting_run_fails(self):
        c = self.grade.companion_checks(self.model(trend=0.05), 5, "32.0")
        self.assertFalse(c["equilibrated"])
        self.assertTrue(c["drifting"] or c["rhat"] > 1.1)

    def test_one_kind_of_start_is_not_a_companion_check(self):
        self.assertIsNone(self.grade.companion_checks(self.model(starts=(0.85,)), 5, "32.0"))

    def test_starting_difference_from_an_ensemble_of_walks(self):
        """Whether the families begin apart is judged from many walks; the run's own first sample is kept beside it."""
        model = self.model()
        rng = np.random.default_rng(2)
        noisy = np.array(model["replica"]["first_sample"]) * (1 + 0.6 * rng.standard_normal((8, 6)))
        model["replica"]["first_sample"] = noisy.tolist()                    # 4 + 4 single walks: too noisy to show it
        base = np.array([0.5, 0.25, 0.12, 450.0, 1000.0, 1700.0])
        names = model["replica"]["headline"]
        ensemble = dict(settings=dict(walks_per_start=64, seed=5),
                        observables={n: dict(difference=(0.0 if n == "R2 1 kb" else -0.5 * base[k]), combined_sem=0.02 * base[k],
                                             z=(None if n == "R2 1 kb" else -25.0)) for k, n in enumerate(names)})
        alone = self.grade.companion_checks(model, 5, "32.0")
        c = self.grade.companion_checks(model, 5, "32.0", ensemble)
        self.assertLess(len(alone["begin_apart"]), 5)
        self.assertEqual(c["begin_together"], ["R2 1 kb"])
        self.assertEqual(len(c["begin_apart"]), 5)
        self.assertEqual(c["start_source"], "64-walk ensemble")
        self.assertEqual(c["start_ensemble"]["walks_per_start"], 64)
        row = c["observables"]["R2 3 kb"]
        self.assertAlmostEqual(row["start_over_value"], -0.5, delta=0.15)
        self.assertEqual(row["first_difference"], alone["observables"]["R2 3 kb"]["first_difference"])
        self.assertTrue(c["equilibrated"], c["failed"])

    def test_start_test_must_be_able_to_show_the_change_that_matters(self):
        c = self.grade.companion_checks(self.model(), 5, "32.0")
        self.assertEqual(c["imprecise"], [])
        self.assertEqual(c["relevant_change"], self.grade.RELEVANT_CHANGE)
        strict = self.grade.companion_checks(self.model(), 5, "32.0", relevant=1e-4)   # no run is that precise
        self.assertFalse(strict["equilibrated"])
        self.assertEqual(sorted(strict["imprecise"]), sorted(strict["begin_apart"]))
        row = strict["observables"]["R2 3 kb"]
        self.assertFalse(row["precise"])
        self.assertAlmostEqual(row["detectable_relative"],
                               self.grade.detectable(row["end_limit"], row["end_degrees_of_freedom"]) * row["end_relative_sem"])

    def test_few_replicas_are_held_to_student_t_limits(self):
        """Standard 1.2: 4 against 4 replicas have about 6 degrees of freedom, and the limit is the t quantile."""
        from chromatin_studio import sampling
        c = self.grade.companion_checks(self.model(), 5, "32.0")
        row = c["observables"]["R2 3 kb"]
        self.assertTrue(3 <= row["end_degrees_of_freedom"] <= 6)
        self.assertAlmostEqual(row["end_limit"], sampling.z_limit(6, row["end_degrees_of_freedom"]))
        self.assertGreater(row["end_limit"], sampling.z_limit(6))               # looser than the normal limit
        self.assertEqual(c["observables"]["P 3 kb"]["drift_degrees_of_freedom"], 7)
        self.assertAlmostEqual(self.grade.detectable(sampling.z_limit(15)), sampling.z_limit(15) + 0.8416, places=3)
        self.assertAlmostEqual(self.grade.detectable(sampling.z_limit(15, 6), 6), 6.0, delta=0.1)   # checked by simulation
        records = self.grade.drift_records({"P 2 kb": np.array([[1.0, 1.1, 0.9, 1.0], [1.0, 1.2, 0.8, 1.1]])})
        self.assertEqual(records[0]["degrees_of_freedom"], 3)

    def test_size_check_of_the_ratio(self):
        """The ratio of the two chains in the doubled system against the main system, errors of all four runs carried."""
        def run(coarse, fine, seed):
            rng = np.random.default_rng(seed)
            def chain(P):
                values = np.array(P) * (1 + 0.004 * rng.standard_normal((2, 8, 3)))
                return dict(replica=dict(bins_kb=[[2, 2], [3, 3], [4, 5]], r2_separations_kb=[1], r2_nm2=np.full((8, 1), 400.0).tolist(),
                                         P={"32.0": values.tolist()}))
            return dict(models=dict(coarse_walled=chain(coarse), fine=chain(fine)))
        main = run([0.50, 0.25, 0.12], [0.60, 0.20, 0.10], 1)
        same = run([0.40, 0.20, 0.096], [0.48, 0.16, 0.08], 2)               # both chains lose 20%: the ratio is unchanged
        moved = run([0.40, 0.20, 0.096], [0.48, 0.16, 0.10], 3)              # the last bin's ratio moves by 20%
        records = self.grade.ratio_records(main, same, 5, "32.0")
        self.assertEqual([r["observable"] for r in records], ["ratio 2 kb", "ratio 3 kb", "ratio 4-5 kb"])
        self.assertAlmostEqual(records[0]["ratio_main"], 0.5 / 0.6, delta=0.01)
        self.assertTrue(all(abs(r["z"]) < 3 for r in records))
        self.assertAlmostEqual(records[0]["relative_combined_sem"], 0.004 * 2 / np.sqrt(16), delta=0.001)
        records = self.grade.ratio_records(main, moved, 5, "32.0")
        self.assertGreater(abs(records[2]["z"]), 10)
        self.assertTrue(14 < records[2]["degrees_of_freedom"] <= 28)        # four runs of 8 replicas
        self.assertAlmostEqual(records[2]["relative_difference"], -0.2, delta=0.03)
        del moved["models"]["fine"]
        self.assertIsNone(self.grade.ratio_records(main, moved, 5, "32.0"))

    def test_ratio_label_needs_both_doubled_runs(self):
        def graded(equilibrated):
            block = dict(label="preliminary", unmet=["system_size"])
            return dict(block=block, companions=dict(system_size=dict(equilibrated=equilibrated)), records={}, max_kb=5)
        def run(P_fine):
            rng = np.random.default_rng(4)
            def chain(P):
                return dict(replica=dict(bins_kb=[[2, 2], [3, 3], [4, 5]], r2_separations_kb=[1], r2_nm2=np.full((8, 1), 400.0).tolist(),
                                         P={"32.0": (np.array(P) * (1 + 0.004 * rng.standard_normal((2, 8, 3)))).tolist()}))
            return dict(models=dict(coarse_walled=chain([0.5, 0.25, 0.12]), fine=chain(P_fine)))
        main, same, moved = run([0.6, 0.2, 0.1]), run([0.6, 0.2, 0.1]), run([0.6, 0.2, 0.125])
        both = dict(coarse_walled=graded(True), fine=graded(True))
        self.assertEqual(self.grade.grade_ratio(main, same, both, "32.0")["label"], "research_grade")
        out = self.grade.grade_ratio(main, moved, both, "32.0")
        self.assertEqual((out["label"], out["unmet"]), ("preliminary", ["system_size"]))
        self.assertEqual([r["met_up_to_here"] for r in out["size_checks"]], [True, True, False])
        one = dict(coarse_walled=graded(True), fine=graded(False))
        self.assertEqual(self.grade.grade_ratio(main, same, one, "32.0")["unmet"], ["system_size"])
        self.assertEqual(self.grade.grade_ratio(main, None, both, "32.0")["unmet"], ["system_size"])
        both["fine"]["block"]["unmet"] = ["system_size", "time_step"]
        self.assertEqual(self.grade.grade_ratio(main, same, both, "32.0")["unmet"], ["time_step"])

    def test_clear_but_small_difference_is_met_and_reported(self):
        """Standard 1.1: a half-step or size difference under 1% counts as met and is listed; a larger one does not."""
        from chromatin_studio import sampling
        rng = np.random.default_rng(5)
        main = {"R2 1 kb": 466.0 * (1 + 1e-4 * rng.standard_normal(16)), "P 3 kb": 0.25 * (1 + 0.01 * rng.standard_normal(16))}
        half = {"R2 1 kb": 466.0 * (1.0005 + 1e-4 * rng.standard_normal(8)), "P 3 kb": 0.25 * (1 + 0.01 * rng.standard_normal(8))}
        z, rows = self.grade.worst_z(main, half)
        self.assertGreater(z, 5)
        self.assertGreater(rows["R2 1 kb"]["difference"], 0)                # companion minus main
        records = self.grade.difference_records(rows)
        common = dict(kind="steady_state", tau=1.0, tau_source="measured", tau_resolved=True, burn_in=6, production=11,
                      replicas=16, independent_starts=True, drift_z=0.5, rhat=1.01, start_z=0.5, tests=2)
        block = sampling.grade(timestep_checks=records, **common)
        step = next(c for c in block["criteria"] if c["id"] == "time_step")
        self.assertEqual(step["status"], "met")
        self.assertEqual([e["observable"] for e in block["small_differences"]], ["R2 1 kb"])
        self.assertRegex(self.grade.small_difference_text(block["small_differences"][0]), r"^R2 1 kb changes by \+0\.0[45]\d*% \+/- ")
        self.assertIn("at half the time step", self.grade.small_difference_text(block["small_differences"][0]))
        half["P 3 kb"] = half["P 3 kb"] * 1.05
        block = sampling.grade(timestep_checks=self.grade.difference_records(self.grade.worst_z(main, half)[1]), **common)
        self.assertEqual(next(c for c in block["criteria"] if c["id"] == "time_step")["status"], "not_met")


@unittest.skipUnless(HAS_NUMBA, "numba not installed")
class ContactsByPositionInTheSphere(unittest.TestCase):
    """A chain is folded back at the wall of its sphere; the comparison tool sorts contacts by where the pair sits."""

    def test_sorting_matches_a_pair_by_pair_count(self):
        import polymer_match
        rng = np.random.default_rng(0)
        x = rng.normal(0, 2.0, (2, 60, 3))                                   # 2 replicas, 12 beads of 5 monomers
        nm, radius, cut, shells = 10.0, 3.0, 25.0, 4
        got = polymer_match.wall_sums(x, 5, nm, cut, radius, shells=shells, max_kb=8)
        beads = x.reshape(2, 12, 5, 3).mean(2)
        edges = [((k + 1) / shells) ** (1 / 3) for k in range(shells)]
        want = np.zeros_like(got)
        for b in range(2):
            for s in range(1, 9):
                for i in range(12 - s):
                    r = np.linalg.norm(beads[b, i + s // 2]) / radius        # the bead midway between the two
                    k = min(sum(r > e for e in edges), shells - 1)           # the last shell takes beads outside the radius
                    d2 = ((beads[b, i + s] - beads[b, i]) ** 2).sum() * nm ** 2
                    want[b, s - 1, k] += (d2, d2 < cut ** 2, 1)
        np.testing.assert_allclose(got, want, rtol=1e-12)
        self.assertEqual(got[..., 2].sum(), 2 * sum(12 - s for s in range(1, 9)))      # every pair is in exactly one shell
        short = polymer_match.wall_sums(x[:, :20], 5, nm, cut, radius, shells=shells, max_kb=8)   # 4 beads: separations to 3 kb
        self.assertTrue((short[:, 3:] == 0).all() and short[:, 2, :, 2].sum() == 2)

    def test_run_adds_the_record_up_without_changing_the_trajectory(self):
        import polymer_match
        params = dict(PARAMS, group=5)
        chain = lambda: chain_cpu.Chain(np.zeros((3, 150), dtype=int), np.zeros((1, 1)), params, 6.0, dt=0.0125, seed=3)
        fn = lambda x: polymer_match.wall_sums(x, 5, params["nm_per_unit"], 32.0, 6.0, max_kb=20)
        kw = dict(warmup_steps=400, production_steps=1200, sample_every=200, cutoffs_nm=(32.0,), log=lambda m: None)
        plain = chain_cpu.run(chain(), **kw)
        self.assertIsNone(plain["observable_sums"])
        with tempfile.TemporaryDirectory() as tmp:
            res = chain_cpu.run(chain(), sums_fn=fn, checkpoint=os.path.join(tmp, "ck.npz"), **kw)
            np.testing.assert_array_equal(res["contact_series"], plain["contact_series"])      # the record only reads positions
            sums = res["observable_sums"]
            self.assertEqual(sums.shape, (2, 3, 20, polymer_match.WALL_SHELLS, 3))
            np.testing.assert_array_equal(sums[..., 2].sum(axis=(0, 3)), 6 * (30 - np.arange(1, 21)) * np.ones((3, 1)))
            # summed over the shells it is the contact probability and the mean square distance the run accumulates anyway
            P = res["counts"].sum(0)[0] / res["samples"].sum()
            for s in (1, 5, 20):
                np.testing.assert_allclose(sums[:, :, s - 1, :, 1].sum(axis=(0, 2)) / sums[:, :, s - 1, :, 2].sum(axis=(0, 2)),
                                           [np.diagonal(P[b], s).mean() for b in range(3)], rtol=1e-6)
                np.testing.assert_allclose(sums[:, :, s - 1, :, 0].sum(axis=(0, 2)) / sums[:, :, s - 1, :, 2].sum(axis=(0, 2)),
                                           [np.diagonal(res["mean_sq_distance"][b], s).mean() * params["nm_per_unit"] ** 2
                                            for b in range(3)], rtol=1e-5)
            old = os.path.join(tmp, "old.npz")
            chain_cpu.run(chain(), checkpoint=old, **kw)
            with self.assertRaises(ValueError):                              # a state saved without the record is not continued with it
                chain_cpu.run(chain(), sums_fn=fn, checkpoint=old, **kw)

    def test_table_compares_all_pairs_with_the_inner_shells(self):
        import polymer_match
        sums = np.zeros((2, 4, 10, 8, 3))
        sums[..., 2] = 100.0                                                 # pairs
        sums[..., 1] = 10.0                                                  # contacts: 10% everywhere ...
        sums[..., 7, 1] = 50.0                                               # ... but 50% in the shell at the wall
        sums[..., 0] = 400.0
        sums[..., 7, 0] = 200.0                                              # and half the mean square distance there
        rows = polymer_match.wall_table(dict(sums=sums.tolist(), bins_kb=[[2, 2], [6, 10], [11, 20]]))
        self.assertEqual([r["bin_kb"] for r in rows], [[2, 2], [6, 10]])     # a bin beyond the recorded separations is left out
        for r in rows:
            self.assertAlmostEqual(r["P_inner"][0], 0.10)
            self.assertAlmostEqual(r["P_all"][0], 0.15)
            self.assertAlmostEqual(r["P_all_over_inner"][0], 1.5)
            self.assertAlmostEqual(r["r2_all_over_inner"][0], (7 * 4 + 2) / 8 / 4)
            self.assertAlmostEqual(r["P_all_over_inner"][1], 0.0)
