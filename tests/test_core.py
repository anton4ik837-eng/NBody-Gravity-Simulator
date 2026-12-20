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

    def test_head_on_collision_rebounds_without_merging(self):
        a = Body(-4, 0, 2, 0, 2, 5)
        b = Body(4, 0, -1, 0, 1, 5)
        system = NBodySystem([a, b])
        p0 = system.total_momentum()
        system.resolve_collisions()
        self.assertEqual(len(system.bodies), 2)
        self.assertLess(a.vx, 2)
        self.assertGreater(b.vx, -1)
        p1 = system.total_momentum()
        self.assertAlmostEqual(p0[0], p1[0], places=10)
        self.assertAlmostEqual(p0[1], p1[1], places=10)

    def test_glancing_collision_generates_spin(self):
        a = Body(-4, -2, 2, 0, 1, 5)
        b = Body(4, 2, -2, 0, 1, 5)
        system = NBodySystem([a, b])
        system.resolve_collisions()
        self.assertNotEqual(a.omega, 0)
        self.assertNotEqual(b.omega, 0)

    def test_separating_bodies_do_not_receive_impulse(self):
        a = Body(-4, 0, -1, 0, 1, 5)
        b = Body(4, 0, 1, 0, 1, 5)
        system = NBodySystem([a, b])
        before = (a.vx, b.vx)
        system.resolve_collisions()
        self.assertEqual(before, (a.vx, b.vx))

    def test_collision_settings_and_spin_round_trip(self):
        system = NBodySystem([Body(0, 0, 1, 2, 3, 4, omega=0.75)])
        system.restitution = 0.6
        system.friction = 0.3
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scene.json"
            system.save_json(path)
            loaded = NBodySystem.load_json(path)
        self.assertAlmostEqual(loaded.bodies[0].omega, 0.75)
        self.assertAlmostEqual(loaded.restitution, 0.6)
        self.assertAlmostEqual(loaded.friction, 0.3)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            Body(0, 0, 0, 0, 0)
        with self.assertRaises(ValueError):
            NBodySystem([], g=-1)
        with self.assertRaises(ValueError):
            demo_system().step(0)

    def test_json_round_trip(self):
        system = demo_system()
        system.boundary = "wrap"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "scene.json"
            system.save_json(path)
            loaded = NBodySystem.load_json(path)
        self.assertEqual(len(loaded.bodies), 4)
        self.assertEqual(loaded.boundary, "wrap")
        self.assertEqual(loaded.bodies[0].kind, "star")


    def test_energetic_impact_fragments_and_conserves_mass_momentum(self):
        a = Body(-4, 0, 10, 0, 10, 5)
        b = Body(4, 0, -10, 0, 10, 5)
        system = NBodySystem([a, b], g=1.0)
        p0 = system.total_momentum()
        mass0 = sum(x.mass for x in system.bodies)
        system.resolve_collisions()
        self.assertEqual(len(system.bodies), 4)
        self.assertTrue(all(x.kind == "fragment" for x in system.bodies))
        self.assertAlmostEqual(sum(x.mass for x in system.bodies), mass0, places=10)
        p1 = system.total_momentum()
        self.assertAlmostEqual(p0[0], p1[0], places=9)
        self.assertAlmostEqual(p0[1], p1[1], places=9)

    def test_star_color_changes_with_temperature(self):
        cool = Body(0, 0, 0, 0, 100, 5, kind="star", temperature_k=3000)
        hot = Body(0, 0, 0, 0, 100, 5, kind="star", temperature_k=12000)
        self.assertNotEqual(cool.color, hot.color)
        self.assertGreater(hot.color[2], cool.color[2])

    def test_body_limit(self):
        system = NBodySystem([Body(i * 20, 0, 0, 0, 1) for i in range(MAX_BODIES)])
        with self.assertRaises(ValueError):
            system.add_body(Body(0, 0, 0, 0, 1))


if __name__ == "__main__":
    unittest.main()
