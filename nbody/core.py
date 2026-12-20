"""2D N-body gravity with rigid-disc contact impulses and spin."""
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
MAX_ADAPTIVE_SUBSTEPS = 512
DEFAULT_RESTITUTION = 0.35
DEFAULT_FRICTION = 0.18
CONTACT_SLOP = 0.01
POSITION_CORRECTION = 0.8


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
    omega: float = 0.0

    def __post_init__(self):
        values = (self.x, self.y, self.vx, self.vy, self.mass, self.radius, self.omega)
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

    @property
    def moment_of_inertia(self):
        # Uniform solid disc: I = 1/2 m r^2.
        return 0.5 * self.mass * self.radius * self.radius


class NBodySystem:
    """Newtonian pair gravity + 2D rigid-disc collision impulses."""

    def __init__(self, bodies: Iterable[Body] | None = None, g: float = DEFAULT_G):
        self.bodies = list(bodies or [])
        self.g = float(g)
        if not math.isfinite(self.g) or self.g < 0:
            raise ValueError("G должно быть конечным неотрицательным числом")
        if len(self.bodies) > MAX_BODIES:
            raise ValueError(f"Допускается не более {MAX_BODIES} тел")
        self.collisions = True
        self.restitution = DEFAULT_RESTITUTION
        self.friction = DEFAULT_FRICTION
        self.boundary = "none"
        self.last_collision = None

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

    @staticmethod
    def _cross(ax, ay, bx, by):
        return ax * by - ay * bx

    def _resolve_pair(self, a: Body, b: Body):
        dx, dy = b.x - a.x, b.y - a.y
        distance_sq = dx * dx + dy * dy
        radius_sum = a.radius + b.radius
        if distance_sq >= radius_sum * radius_sum:
            return False

        distance = math.sqrt(distance_sq) if distance_sq > 1e-18 else 0.0
        if distance == 0:
            # Deterministic fallback normal for coincident centers.
            nx, ny = 1.0, 0.0
        else:
            nx, ny = dx / distance, dy / distance
        tx, ty = -ny, nx

        inv_ma, inv_mb = 1.0 / a.mass, 1.0 / b.mass
        inv_sum = inv_ma + inv_mb

        # Separate overlapping discs using inverse-mass weighting.
        penetration = radius_sum - distance
        correction = max(penetration - CONTACT_SLOP, 0.0) * POSITION_CORRECTION / inv_sum
        a.x -= nx * correction * inv_ma
        a.y -= ny * correction * inv_ma
        b.x += nx * correction * inv_mb
        b.y += ny * correction * inv_mb

        # Contact-point velocity includes the tangential speed from spin.
        rvx, rvy = b.vx - a.vx, b.vy - a.vy
        vn = rvx * nx + rvy * ny
        if vn < 0.0:
            ra, rb = a.radius, b.radius
            vtan = rvx * tx + rvy * ty - a.omega * ra - b.omega * rb

            # Normal impulse: Jn = -(1+e) (v_rel . n) / (1/m1 + 1/m2).
            jn = -(1.0 + self.restitution) * vn / inv_sum
            a.vx -= jn * nx * inv_ma
            a.vy -= jn * ny * inv_ma
            b.vx += jn * nx * inv_mb
            b.vy += jn * ny * inv_mb

            # Tangential impulse with Coulomb friction and rotational inertia.
            inv_ia = 1.0 / a.moment_of_inertia
            inv_ib = 1.0 / b.moment_of_inertia
            tangent_mass = inv_sum + ra * ra * inv_ia + rb * rb * inv_ib
            jt_unclamped = -vtan / tangent_mass
            jt = max(-self.friction * jn, min(self.friction * jn, jt_unclamped))

            a.vx -= jt * tx * inv_ma
            a.vy -= jt * ty * inv_ma
            b.vx += jt * tx * inv_mb
            b.vy += jt * ty * inv_mb
            a.omega -= ra * jt * inv_ia
            b.omega -= rb * jt * inv_ib

            speed = math.hypot(rvx, rvy)
            impact_parameter = (abs(self._cross(dx, dy, rvx, rvy)) /
                                (max(speed, 1e-12) * radius_sum))
            self.last_collision = {
                "normal_speed": abs(vn),
                "tangential_speed": abs(vtan),
                "impact_parameter": min(1.0, impact_parameter),
                "normal_impulse": jn,
                "tangential_impulse": jt,
            }
        return True

    def resolve_collisions(self):
        """Resolve overlaps with restitution/friction impulses; no automatic merging."""
        if not self.collisions:
            return
        # A few passes handle a body touching more than one neighbour.
        for _ in range(4):
            found = False
            for i, a in enumerate(self.bodies):
                for b in self.bodies[i + 1:]:
                    if self._resolve_pair(a, b):
                        found = True
            if not found:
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
        max_speed = max(math.hypot(b.vx, b.vy) for b in self.bodies)
        min_radius = min(b.radius for b in self.bodies)
        by_distance = math.ceil(max_speed * dt / max(1.0, min_radius * 0.35))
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

    def total_angular_momentum(self):
        return sum(b.mass * (b.x * b.vy - b.y * b.vx) +
                   b.moment_of_inertia * b.omega for b in self.bodies)

    def total_energy(self):
        kinetic = sum(0.5 * b.mass * (b.vx * b.vx + b.vy * b.vy) +
                      0.5 * b.moment_of_inertia * b.omega * b.omega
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
            "restitution": self.restitution, "friction": self.friction,
            "boundary": self.boundary,
            "bodies": [{
                "x": b.x, "y": b.y, "vx": b.vx, "vy": b.vy,
                "mass": b.mass, "radius": b.radius, "color": list(b.color),
                "name": b.name, "kind": b.kind, "omega": b.omega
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
        system.restitution = float(data.get("restitution", DEFAULT_RESTITUTION))
        system.friction = float(data.get("friction", DEFAULT_FRICTION))
        if not 0 <= system.restitution <= 1 or system.friction < 0:
            raise ValueError("Некорректные параметры столкновений")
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
