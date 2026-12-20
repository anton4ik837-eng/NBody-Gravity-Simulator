import math, tempfile, unittest
from pathlib import Path
from nbody.core import Body, NBodySystem, demo_system, MAX_BODIES

class PhysicsTests(unittest.TestCase):
    def test_attraction_direction(self):
        s=NBodySystem([Body(-50,0,0,0,10),Body(50,0,0,0,10)])
        ax=s.accelerations()
        self.assertGreater(ax[0][0],0); self.assertLess(ax[1][0],0)
    def test_pair_force_momentum_balance(self):
        s=NBodySystem([Body(-50,3,0,0,10),Body(50,-3,0,0,20)])
        ax=s.accelerations()
        fx=sum(b.mass*a[0] for b,a in zip(s.bodies,ax))
        fy=sum(b.mass*a[1] for b,a in zip(s.bodies,ax))
        self.assertAlmostEqual(fx,0,places=10); self.assertAlmostEqual(fy,0,places=10)
    def test_momentum_conserved_without_boundaries_or_collisions(self):
        s=NBodySystem([Body(-40,0,0,1,10),Body(40,0,0,-.5,15)])
        p0=s.total_momentum()
        for _ in range(1000): s.step(.001)
        p1=s.total_momentum()
        self.assertAlmostEqual(p0[0],p1[0],places=8)
        self.assertAlmostEqual(p0[1],p1[1],places=8)
    def test_invalid_inputs(self):
        with self.assertRaises(ValueError): Body(0,0,0,0,0)
        with self.assertRaises(ValueError): NBodySystem([],g=-1)
        with self.assertRaises(ValueError): demo_system().step(0)
    def test_collision_separates_and_reverses_normal_velocity(self):
        s=NBodySystem([Body(-4,0,1,0,1,5),Body(4,0,-1,0,1,5)])
        s.collisions=True; s.resolve_collisions()
        self.assertLess(s.bodies[0].vx,0); self.assertGreater(s.bodies[1].vx,0)
        self.assertGreaterEqual(math.hypot(s.bodies[1].x-s.bodies[0].x,s.bodies[1].y-s.bodies[0].y),10-1e-8)
    def test_json_round_trip(self):
        s=demo_system(); s.collisions=True; s.boundary="wrap"
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"scene.json"; s.save_json(p); loaded=NBodySystem.load_json(p)
        self.assertEqual(len(loaded.bodies),4)
        self.assertTrue(loaded.collisions); self.assertEqual(loaded.boundary,"wrap")
    def test_body_limit(self):
        s=NBodySystem([Body(i*20,0,0,0,1) for i in range(MAX_BODIES)])
        with self.assertRaises(ValueError): s.add_body(Body(0,0,0,0,1))

if __name__=="__main__": unittest.main()