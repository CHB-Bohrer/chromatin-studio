"""Strand-crossing counter and territory intermixing (read-only diagnostics)."""
import math
import unittest

import numpy as np

from chromatin_studio.components.core import bare_config, validated
from chromatin_studio.engine import Simulation
from chromatin_studio.topology import (CrossingCounter, crossing_barrier_estimate, crossing_events,
                                       intermixing_index)


def two_bonds(z, x=0.5):
    """Bond 0 along x at the origin; bond 4 along y at height z above it; beads 2-3 far away."""
    return np.array([[0, 0, 0], [1, 0, 0], [5, 5, 5], [6, 5, 5], [x, -0.5, z], [x, 0.5, z]], dtype=float)


def chain_model(beads, repulsion, seed=3):
    radius = (3 * beads / (4 * math.pi * 0.3)) ** (1 / 3)
    return validated(bare_config(beads, seed=seed, dt=0.004, radius=round(radius, 3), bond_length=1.0, bond_k=200.0,
                                 persistence_length=0.05, repulsion=repulsion, diffusion=0.08))


class CrossingEventTests(unittest.TestCase):
    def test_a_bond_passing_through_another_is_one_event(self):
        found = crossing_events(two_bonds(0.3), two_bonds(-0.3))
        self.assertEqual(found["pairs"].tolist(), [[0, 4]])
        self.assertAlmostEqual(float(found["time"][0]), 0.5, places=6)

    def test_approach_without_passing_is_no_event(self):
        self.assertEqual(len(crossing_events(two_bonds(0.3), two_bonds(0.05))["pairs"]), 0)

    def test_passing_beyond_the_end_of_a_bond_is_no_event(self):
        # The lines cross, the bonds do not: bond 4 passes x = 1.5, outside bond 0 (x in 0..1).
        self.assertEqual(len(crossing_events(two_bonds(0.3, x=1.5), two_bonds(-0.3, x=1.5))["pairs"]), 0)

    def test_going_back_reverses_the_sign(self):
        forward = crossing_events(two_bonds(0.3), two_bonds(-0.3))
        back = crossing_events(two_bonds(-0.3), two_bonds(0.3))
        self.assertEqual(int(forward["sign"][0]), -int(back["sign"][0]))

    def test_bonds_that_share_a_bead_are_skipped(self):
        # A hairpin folding through itself: bonds 0 and 1 share bead 1 and cannot cross.
        before = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0.2], [0, 1, 0.2]], dtype=float)
        after = before.copy()
        after[2:, 2] = -0.2
        found = crossing_events(before, after)
        self.assertTrue(all(abs(int(b) - int(a)) >= 2 for a, b in found["pairs"]))

    def test_shapes_are_checked(self):
        with self.assertRaises(ValueError):
            crossing_events(np.zeros((5, 3)), np.zeros((6, 3)))
        self.assertEqual(len(crossing_events(np.zeros((3, 3)), np.zeros((3, 3)))["pairs"]), 0)


class CrossingCounterTests(unittest.TestCase):
    def test_soft_core_crosses_and_a_high_core_does_not(self):
        counts = {}
        for repulsion in (6.0, 60.0):
            sim = Simulation(chain_model(300, repulsion))
            sim.step(100)
            counter = CrossingCounter(sim.n_chromatin)
            counter.update(sim.positions)
            for _ in range(400):
                sim.step(1)
                counter.update(sim.positions)
            summary = counter.summary(sim.dt)
            self.assertEqual(summary["intervals"], 400)
            self.assertEqual(sum(summary["events_by_separation"]), summary["events"])
            counts[repulsion] = summary["events"]
        self.assertGreater(counts[6.0], 10)      # the 3 kT core is crossed constantly
        self.assertEqual(counts[60.0], 0)        # a 30 kT core is not crossed

    def test_counting_does_not_change_the_run(self):
        plain = Simulation(chain_model(120, 6.0))
        watched = Simulation(chain_model(120, 6.0))
        counter = CrossingCounter(watched.n_chromatin)
        for _ in range(30):
            plain.step(1)
            watched.step(1)
            counter.update(watched.positions)
        self.assertTrue(np.array_equal(plain.positions, watched.positions))
        self.assertEqual(plain.rng.random(), watched.rng.random())


class IntermixingTests(unittest.TestCase):
    def test_separate_blocks_score_zero_and_shuffled_blocks_score_one(self):
        rng = np.random.default_rng(1)
        left = rng.normal(size=(200, 3))
        right = rng.normal(size=(200, 3)) + np.array([50.0, 0, 0])
        separate = intermixing_index(np.vstack([left, right]), 200, radius=0.6, min_separation=1)
        self.assertEqual(separate["index"], 0.0)
        cloud = rng.normal(size=(400, 3))
        mixed = intermixing_index(cloud, 200, radius=0.6, min_separation=1)
        self.assertAlmostEqual(mixed["index"], 1.0, delta=0.15)

    def test_no_contacts_gives_no_index(self):
        line = np.column_stack([np.arange(20) * 10.0, np.zeros(20), np.zeros(20)])
        self.assertIsNone(intermixing_index(line, 5)["index"])


class BarrierEstimateTests(unittest.TestCase):
    def test_barrier_rises_with_the_core_and_saturates_by_bond_stretching(self):
        low = crossing_barrier_estimate(6.0, 200.0)
        mid = crossing_barrier_estimate(20.0, 200.0)
        high = crossing_barrier_estimate(2000.0, 200.0)
        self.assertLess(low, mid)
        self.assertLess(mid, high)
        self.assertAlmostEqual(low, 3.0, delta=0.3)            # about the core height while the core is soft
        # A rigid core is crossed only by stretching both bonds to sqrt(2): 2 x k/2 x (sqrt(2) - 1)^2.
        self.assertAlmostEqual(high, 200.0 * (math.sqrt(2) - 1) ** 2, delta=1.0)


if __name__ == "__main__":
    unittest.main()
