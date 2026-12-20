import math
import tempfile
import unittest
from pathlib import Path

from nbody.core import Body, NBodySystem, demo_system, MAX_BODIES


class PhysicsTests(unittest.TestCase):
    def test_attraction_direction(self):
        system = NBodySystem([Body(-50, 0, 0, 0, 10), Body(50, 0, 0, 0, 10)])
        ax = system.accelerations()
        self.assertGreater(ax[0][0], 0)
        self.assertLess(ax[1][0], 0)

    def test_pair_force_momentum_balance(self):
        system = NBodySystem([Body(-50, 3, 0, 0, 10), Body(50, -3, 0, 0, 20)])
        ax = system.accelerations()
        fx = sum(body.mass * acc[0] for body, acc in zip(system.bodies, ax))
        fy = sum(body.mass * acc[1] for body, acc in zip(system.bodies, ax))
        self.assertAlmostEqual(fx, 0, places=10)
        self.assertAlmostEqual(fy, 0, places=10)

    def test_momentum_conserved_without_boundaries_or_collisions(self):
        system = NBodySystem([Body(-40, 0, 0, 1, 10), Body(40, 0, 0, -0.5, 15)])
        system.collisions = False
        p0 = system.total_momentum()
        for _ in range(1000):
            system.step(0.001)
        p1 = system.total_momentum()
        self.assertAlmostEqual(p0[0], p1[0], places=8)
        self.assertAlmostEqual(p0[1], p1[1], places=8)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            Body(0, 0, 0, 0, 0)
        with self.assertRaises(ValueError):
            NBodySystem([], g=-1)
        with self.assertRaises(ValueError):
            demo_system().step(0)

    def test_collision_merges_and_conserves_momentum(self):
        system = NBodySystem([
            Body(-4, 0, 1, 0, 2, 5, (255, 0, 0), "A"),
            Body(4, 0, -1, 0, 1, 5, (0, 0, 255), "B"),
        ])
        self.assertTrue(system.collisions)
        p0 = system.total_momentum()
        system.resolve_collisions()
        self.assertEqual(len(system.bodies), 1)
        merged = system.bodies[0]
        self.assertAlmostEqual(merged.mass, 3)
        p1 = system.total_momentum()
        self.assertAlmostEqual(p0[0], p1[0])
        self.assertAlmostEqual(p0[1], p1[1])
        self.assertAlmostEqual(merged.vx, 1 / 3)

    def test_star_type_survives_merge_and_json(self):
        system = NBodySystem([
            Body(0, 0, 0, 0, 100, 10, (255, 200, 80), "STAR", kind="star"),
            Body(5, 0, 0, 0, 2, 5, (80, 150, 255), "P1"),
        ])
        system.resolve_collisions()
        self.assertEqual(len(system.bodies), 1)
        self.assertEqual(system.bodies[0].kind, "star")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scene.json"
            system.save_json(path)
            loaded = NBodySystem.load_json(path)
        self.assertEqual(loaded.bodies[0].kind, "star")

    def test_json_round_trip(self):
        system = demo_system()
        system.collisions = True
        system.boundary = "wrap"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scene.json"
            system.save_json(path)
            loaded = NBodySystem.load_json(path)
        self.assertEqual(len(loaded.bodies), 4)
        self.assertTrue(loaded.collisions)
        self.assertEqual(loaded.boundary, "wrap")
        self.assertEqual(loaded.bodies[0].kind, "star")

    def test_body_limit(self):
        system = NBodySystem([Body(i * 20, 0, 0, 0, 1) for i in range(MAX_BODIES)])
        with self.assertRaises(ValueError):
            system.add_body(Body(0, 0, 0, 0, 1))


if __name__ == "__main__":
    unittest.main()
