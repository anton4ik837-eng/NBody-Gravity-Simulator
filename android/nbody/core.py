"""Shared N-body physics engine. SI-like scaled units; educational 2D model."""
from __future__ import annotations
from dataclasses import dataclass, field
import json
import math
from pathlib import Path
from typing import Iterable

DEFAULT_G = 90.0
SOFTENING = 8.0
MAX_BODIES = 50
TRAIL_LIMIT = 1200


@dataclass
class Body:
    x: float
    y: float
    vx: float
    vy: float
    mass: float
    radius: float = 7.0
    color: tuple[int, int, int] = (100, 190, 255)
    name: str = "Body"
    trail: list[tuple[float, float]] = field(default_factory=list)

    def __post_init__(self):
        values = (self.x, self.y, self.vx, self.vy, self.mass, self.radius)
        if not all(math.isfinite(float(v)) for v in values):
            raise ValueError("Параметры тела должны быть конечными числами")
        if self.mass <= 0:
            raise ValueError("Масса тела должна быть положительной")
        if self.radius < 1:
            raise ValueError("Радиус должен быть не меньше 1")
        self.color = tuple(max(0, min(255, int(c))) for c in self.color)
        if not self.trail:
            self.trail = [(float(self.x), float(self.y))]


class NBodySystem:
    """Pairwise Newtonian gravity with Plummer softening and kick-drift-kick."""
    def __init__(self, bodies: Iterable[Body] | None = None, g: float = DEFAULT_G):
        self.bodies = list(bodies or [])
        self.g = float(g)
        if not math.isfinite(self.g) or self.g < 0:
            raise ValueError("G должно быть конечным неотрицательным числом")
        if len(self.bodies) > MAX_BODIES:
            raise ValueError(f"Допускается не более {MAX_BODIES} тел")
        self.collisions = False
        self.boundary = "none"

    def accelerations(self):
        n = len(self.bodies)
        ax, ay = [0.0]*n, [0.0]*n
        eps2 = SOFTENING * SOFTENING
        for i in range(n):
            a = self.bodies[i]
            for j in range(i+1, n):
                b = self.bodies[j]
                dx, dy = b.x-a.x, b.y-a.y
                r2 = dx*dx + dy*dy + eps2
                inv_r3 = 1.0/(r2*math.sqrt(r2))
                scale = self.g*inv_r3
                ax[i] += scale*b.mass*dx
                ay[i] += scale*b.mass*dy
                ax[j] -= scale*a.mass*dx
                ay[j] -= scale*a.mass*dy
        return list(zip(ax, ay))

    def step(self, dt: float, width: float = 1280, height: float = 800):
        if not math.isfinite(dt) or dt <= 0:
            raise ValueError("dt должен быть конечным положительным числом")
        if not self.bodies:
            return
        a0 = self.accelerations()
        for b, (ax, ay) in zip(self.bodies, a0):
            b.vx += 0.5*ax*dt
            b.vy += 0.5*ay*dt
            b.x += b.vx*dt
            b.y += b.vy*dt
        if self.collisions:
            self.resolve_collisions()
        self.apply_boundaries(width, height)
        a1 = self.accelerations()
        for b, (ax, ay) in zip(self.bodies, a1):
            b.vx += 0.5*ax*dt
            b.vy += 0.5*ay*dt
            b.trail.append((b.x, b.y))
            if len(b.trail) > TRAIL_LIMIT:
                del b.trail[:-TRAIL_LIMIT]

    def resolve_collisions(self):
        for i, a in enumerate(self.bodies):
            for b in self.bodies[i+1:]:
                dx, dy = b.x-a.x, b.y-a.y
                d2 = dx*dx+dy*dy
                min_d = a.radius+b.radius
                if d2 >= min_d*min_d:
                    continue
                dist = math.sqrt(d2) if d2 > 1e-16 else 1e-8
                nx, ny = (dx/dist, dy/dist) if d2 > 1e-16 else (1.0, 0.0)
                ia, ib = 1.0/a.mass, 1.0/b.mass
                inv_sum = ia+ib
                overlap = min_d-dist
                a.x -= nx*overlap*ia/inv_sum
                a.y -= ny*overlap*ia/inv_sum
                b.x += nx*overlap*ib/inv_sum
                b.y += ny*overlap*ib/inv_sum
                rel = (b.vx-a.vx)*nx+(b.vy-a.vy)*ny
                if rel < 0:
                    impulse = -2.0*rel/inv_sum
                    a.vx -= impulse*ia*nx
                    a.vy -= impulse*ia*ny
                    b.vx += impulse*ib*nx
                    b.vy += impulse*ib*ny

    def apply_boundaries(self, width, height):
        if width <= 0 or height <= 0:
            raise ValueError("Размеры области должны быть положительными")
        if self.boundary == "none":
            return
        left, top = -width/2, -height/2
        for b in self.bodies:
            r = b.radius
            if self.boundary == "wrap":
                b.x = (b.x-left) % width + left
                b.y = (b.y-top) % height + top
            elif self.boundary == "reflect":
                if b.x < left+r: b.x, b.vx = left+r, abs(b.vx)
                elif b.x > width/2-r: b.x, b.vx = width/2-r, -abs(b.vx)
                if b.y < top+r: b.y, b.vy = top+r, abs(b.vy)
                elif b.y > height/2-r: b.y, b.vy = height/2-r, -abs(b.vy)
            else:
                raise ValueError("Неизвестный режим границ")

    def total_momentum(self):
        return (sum(b.mass*b.vx for b in self.bodies),
                sum(b.mass*b.vy for b in self.bodies))

    def total_energy(self):
        kinetic = sum(0.5*b.mass*(b.vx*b.vx+b.vy*b.vy) for b in self.bodies)
        potential = 0.0
        eps2 = SOFTENING*SOFTENING
        for i, a in enumerate(self.bodies):
            for b in self.bodies[i+1:]:
                r = math.sqrt((b.x-a.x)**2+(b.y-a.y)**2+eps2)
                potential -= self.g*a.mass*b.mass/r
        return kinetic+potential

    def add_body(self, body: Body):
        if len(self.bodies) >= MAX_BODIES:
            raise ValueError(f"Достигнут лимит {MAX_BODIES} тел")
        self.bodies.append(body)

    def clear_trails(self):
        for b in self.bodies:
            b.trail = [(b.x, b.y)]

    def to_dict(self):
        return {
            "version": 1, "g": self.g, "collisions": self.collisions,
            "boundary": self.boundary,
            "bodies": [{
                "x": b.x, "y": b.y, "vx": b.vx, "vy": b.vy,
                "mass": b.mass, "radius": b.radius, "color": list(b.color),
                "name": b.name
            } for b in self.bodies]
        }

    def save_json(self, path):
        Path(path).write_text(json.dumps(self.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")

    @classmethod
    def from_dict(cls, data):
        if data.get("version") != 1:
            raise ValueError("Неподдерживаемая версия конфигурации")
        bodies = [Body(**item) for item in data["bodies"]]
        system = cls(bodies, data.get("g", DEFAULT_G))
        system.collisions = bool(data.get("collisions", False))
        system.boundary = data.get("boundary", "none")
        if system.boundary not in ("none", "reflect", "wrap"):
            raise ValueError("Некорректный режим границ")
        return system

    @classmethod
    def load_json(cls, path):
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def demo_system():
    g, m = DEFAULT_G, 1500.0
    bodies = [Body(0, 0, 0, 0, m, 18, (255, 205, 105), "STAR")]
    for x, y, mass, radius, color, name in [
        (175, 0, 12, 8, (91,190,255), "A"),
        (-270, 0, 22, 10, (255,118,145), "B"),
        (0, 340, 8, 6, (128,235,190), "C")
    ]:
        r = math.hypot(x, y)
        speed = math.sqrt(g*m*r*r / ((r*r+SOFTENING**2)**1.5))
        vx, vy = (-speed*y/r, speed*x/r)
        bodies.append(Body(x, y, vx, vy, mass, radius, color, name))
    return NBodySystem(bodies)
