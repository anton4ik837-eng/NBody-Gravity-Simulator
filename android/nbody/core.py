"""Shared N-body physics engine with adaptive integration and physical mergers."""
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
MAX_SUBSTEP = 0.01
MAX_ADAPTIVE_SUBSTEPS = 256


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
    kind: str = "planet"

    def __post_init__(self):
        values = (self.x, self.y, self.vx, self.vy, self.mass, self.radius)
        if not all(math.isfinite(float(v)) for v in values):
            raise ValueError("Параметры тела должны быть конечными числами")
        if self.mass <= 0:
            raise ValueError("Масса тела должна быть положительной")
        if self.radius < 1:
            raise ValueError("Радиус должен быть не меньше 1")
        if self.kind not in ("planet", "star"):
            raise ValueError("Тип тела должен быть planet или star")
        self.color = tuple(max(0, min(255, int(c))) for c in self.color)
        if not self.trail:
            self.trail = [(float(self.x), float(self.y))]


class NBodySystem:
    """Pairwise Newtonian gravity, adaptive Velocity-Verlet and merger collisions."""

    def __init__(self, bodies: Iterable[Body] | None = None, g: float = DEFAULT_G):
        self.bodies = list(bodies or [])
        self.g = float(g)
        if not math.isfinite(self.g) or self.g < 0:
            raise ValueError("G должно быть конечным неотрицательным числом")
        if len(self.bodies) > MAX_BODIES:
            raise ValueError(f"Допускается не более {MAX_BODIES} тел")
        self.collisions = True
        self.boundary = "none"

    def accelerations(self):
        n = len(self.bodies)
        ax, ay = [0.0] * n, [0.0] * n
        eps2 = SOFTENING * SOFTENING
        for i in range(n):
            a = self.bodies[i]
            for j in range(i + 1, n):
                b = self.bodies[j]
                dx, dy = b.x - a.x, b.y - a.y
                r2 = dx * dx + dy * dy + eps2
                inv_r3 = 1.0 / (r2 * math.sqrt(r2))
                scale = self.g * inv_r3
                ax[i] += scale * b.mass * dx
                ay[i] += scale * b.mass * dy
                ax[j] -= scale * a.mass * dx
                ay[j] -= scale * a.mass * dy
        return list(zip(ax, ay))

    def _merge_pair(self, i: int, j: int):
        a, b = self.bodies[i], self.bodies[j]
        mass = a.mass + b.mass
        x = (a.x * a.mass + b.x * b.mass) / mass
        y = (a.y * a.mass + b.y * b.mass) / mass
        vx = (a.vx * a.mass + b.vx * b.mass) / mass
        vy = (a.vy * a.mass + b.vy * b.mass) / mass
        # In 2D, area is proportional to radius squared.
        radius = math.sqrt(a.radius * a.radius + b.radius * b.radius)
        color = tuple(round((ca * a.mass + cb * b.mass) / mass)
                      for ca, cb in zip(a.color, b.color))
        is_star = a.kind == "star" or b.kind == "star"
        name = "STAR" if is_star else f"{a.name}+{b.name}"
        merged = Body(x, y, vx, vy, mass, radius, color, name,
                      kind="star" if is_star else "planet")
        merged.trail = (a.trail + b.trail + [(x, y)])[-TRAIL_LIMIT:]
        self.bodies.pop(j)
        self.bodies.pop(i)
        self.bodies.append(merged)

    def resolve_collisions(self):
        """Merge overlapping bodies, conserving total mass and linear momentum."""
        merged_any = True
        while merged_any:
            merged_any = False
            for i in range(len(self.bodies)):
                if merged_any:
                    break
                a = self.bodies[i]
                for j in range(i + 1, len(self.bodies)):
                    b = self.bodies[j]
                    dx, dy = b.x - a.x, b.y - a.y
                    min_dist = a.radius + b.radius
                    if dx * dx + dy * dy <= min_dist * min_dist:
                        self._merge_pair(i, j)
                        merged_any = True
                        break

    def _step_once(self, dt: float, width: float, height: float):
        if not self.bodies:
            return
        a0 = self.accelerations()
        for body, (ax, ay) in zip(self.bodies, a0):
            body.vx += 0.5 * ax * dt
            body.vy += 0.5 * ay * dt
            body.x += body.vx * dt
            body.y += body.vy * dt
        if self.collisions:
            self.resolve_collisions()
        self.apply_boundaries(width, height)
        a1 = self.accelerations()
        for body, (ax, ay) in zip(self.bodies, a1):
            body.vx += 0.5 * ax * dt
            body.vy += 0.5 * ay * dt
            body.trail.append((body.x, body.y))
            if len(body.trail) > TRAIL_LIMIT:
                del body.trail[:-TRAIL_LIMIT]

    def step(self, dt: float, width: float = 1280, height: float = 800):
        if not math.isfinite(dt) or dt <= 0:
            raise ValueError("dt должен быть конечным положительным числом")
        if width <= 0 or height <= 0:
            raise ValueError("Размеры области должны быть положительными")
        if not self.bodies:
            return
        # Limit both elapsed time and the distance travelled per substep to
        # reduce tunnelling through small bodies during fast encounters.
        max_speed = max(math.hypot(b.vx, b.vy) for b in self.bodies)
        min_radius = min(b.radius for b in self.bodies)
        by_distance = math.ceil(max_speed * dt / max(1.0, min_radius * 0.5))
        substeps = min(MAX_ADAPTIVE_SUBSTEPS,
                       max(1, math.ceil(dt / MAX_SUBSTEP), by_distance))
        h = dt / substeps
        for _ in range(substeps):
            self._step_once(h, width, height)

    def apply_boundaries(self, width, height):
        if width <= 0 or height <= 0:
            raise ValueError("Размеры области должны быть положительными")
        if self.boundary == "none":
            return
        left, top = -width / 2, -height / 2
        for body in self.bodies:
            r = body.radius
            if self.boundary == "wrap":
                body.x = (body.x - left) % width + left
                body.y = (body.y - top) % height + top
            elif self.boundary == "reflect":
                if body.x < left + r:
                    body.x, body.vx = left + r, abs(body.vx)
                elif body.x > width / 2 - r:
                    body.x, body.vx = width / 2 - r, -abs(body.vx)
                if body.y < top + r:
                    body.y, body.vy = top + r, abs(body.vy)
                elif body.y > height / 2 - r:
                    body.y, body.vy = height / 2 - r, -abs(body.vy)
            else:
                raise ValueError("Неизвестный режим границ")

    def total_momentum(self):
        return (sum(b.mass * b.vx for b in self.bodies),
                sum(b.mass * b.vy for b in self.bodies))

    def total_energy(self):
        kinetic = sum(0.5 * b.mass * (b.vx * b.vx + b.vy * b.vy)
                      for b in self.bodies)
        potential = 0.0
        eps2 = SOFTENING * SOFTENING
        for i, a in enumerate(self.bodies):
            for b in self.bodies[i + 1:]:
                r = math.sqrt((b.x - a.x) ** 2 + (b.y - a.y) ** 2 + eps2)
                potential -= self.g * a.mass * b.mass / r
        return kinetic + potential

    def add_body(self, body: Body):
        if len(self.bodies) >= MAX_BODIES:
            raise ValueError(f"Достигнут лимит {MAX_BODIES} тел")
        self.bodies.append(body)

    def clear_trails(self):
        for body in self.bodies:
            body.trail = [(body.x, body.y)]

    def to_dict(self):
        return {
            "version": 1, "g": self.g, "collisions": self.collisions,
            "boundary": self.boundary,
            "bodies": [{
                "x": b.x, "y": b.y, "vx": b.vx, "vy": b.vy,
                "mass": b.mass, "radius": b.radius, "color": list(b.color),
                "name": b.name, "kind": b.kind
            } for b in self.bodies]
        }

    def save_json(self, path):
        Path(path).write_text(json.dumps(self.to_dict(), ensure_ascii=False, indent=2),
                              encoding="utf-8")

    @classmethod
    def from_dict(cls, data):
        if data.get("version") != 1:
            raise ValueError("Неподдерживаемая версия конфигурации")
        bodies = [Body(**item) for item in data["bodies"]]
        system = cls(bodies, data.get("g", DEFAULT_G))
        system.collisions = bool(data.get("collisions", True))
        system.boundary = data.get("boundary", "none")
        if system.boundary not in ("none", "reflect", "wrap"):
            raise ValueError("Некорректный режим границ")
        return system

    @classmethod
    def load_json(cls, path):
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def demo_system():
    g, mass = DEFAULT_G, 1500.0
    bodies = [Body(0, 0, 0, 0, mass, 18, (255, 205, 105), "STAR",
                   kind="star")]
    for x, y, body_mass, radius, color, name in [
        (175, 0, 12, 8, (91, 190, 255), "A"),
        (-270, 0, 22, 10, (255, 118, 145), "B"),
        (0, 340, 8, 6, (128, 235, 190), "C")
    ]:
        r = math.hypot(x, y)
        speed = math.sqrt(g * mass * r * r / ((r * r + SOFTENING ** 2) ** 1.5))
        vx, vy = (-speed * y / r, speed * x / r)
        bodies.append(Body(x, y, vx, vy, body_mass, radius, color, name))
    return NBodySystem(bodies)
