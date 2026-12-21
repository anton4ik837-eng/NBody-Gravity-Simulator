"""Touch-first Android UI for the N-body gravity simulator."""
import math

from kivy.app import App
from kivy.clock import Clock
from kivy.graphics import Color, Ellipse, Line, Rectangle
from kivy.uix.boxlayout import BoxLayout
from kivy.uix.button import Button
from kivy.uix.label import Label
from kivy.uix.popup import Popup
from kivy.uix.gridlayout import GridLayout
from kivy.uix.textinput import TextInput
from kivy.uix.widget import Widget

from nbody.core import Body, demo_system, MAX_BODIES, blackbody_color

LAUNCH_SCALE = 0.65


class SpaceView(Widget):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.system = demo_system()
        self.paused = False
        self.show_trails = True
        self.elapsed = 0.0
        self.zoom = 1.0
        self.camera_x = 0.0
        self.camera_y = 0.0
        self.mode = "planet"
        self.gesture = None
        Clock.schedule_interval(self.update, 1 / 60)
        self.bind(pos=self.redraw, size=self.redraw)

    def update(self, dt):
        dt = min(dt, 0.04)
        if not self.paused:
            self.system.step(dt, max(1, self.width), max(1, self.height))
            self.elapsed += dt
        self.redraw()

    def world_to_screen(self, x, y):
        return (self.center_x + self.camera_x + x * self.zoom,
                self.center_y + self.camera_y + y * self.zoom)

    def screen_to_world(self, x, y):
        return ((x - self.center_x - self.camera_x) / self.zoom,
                (y - self.center_y - self.camera_y) / self.zoom)

    def redraw(self, *_):
        self.canvas.clear()
        with self.canvas:
            Color(0.027, 0.043, 0.09, 1)
            Rectangle(pos=self.pos, size=self.size)

            # World-anchored grid follows camera movement and zoom.
            spacing = max(24, 50 * self.zoom)
            ox = (self.center_x + self.camera_x) % spacing
            oy = (self.center_y + self.camera_y) % spacing
            Color(0.09, 0.14, 0.23, 1)
            x = self.x + (ox - self.x) % spacing
            while x < self.right:
                Line(points=[x, self.y, x, self.top], width=0.5)
                x += spacing
            y = self.y + (oy - self.y) % spacing
            while y < self.top:
                Line(points=[self.x, y, self.right, y], width=0.5)
                y += spacing

            if self.show_trails:
                for body in self.system.bodies:
                    if len(body.trail) > 1:
                        Color(*(c / 255 for c in body.color), 0.62)
                        points = []
                        stride = max(1, len(body.trail) // 250)
                        for wx, wy in body.trail[::stride]:
                            sx, sy = self.world_to_screen(wx, wy)
                            points.extend([sx, sy])
                        if len(points) >= 4:
                            Line(points=points, width=1)

            for body in self.system.bodies:
                sx, sy = self.world_to_screen(body.x, body.y)
                radius = max(2, body.radius * self.zoom)
                if body.kind == "star":
                    Color(1.0, 0.72, 0.25, 0.16)
                    Ellipse(pos=(sx - radius * 1.8, sy - radius * 1.8),
                            size=(radius * 3.6, radius * 3.6))
                Color(*(c / 255 for c in body.color), 1)
                Ellipse(pos=(sx - radius, sy - radius),
                        size=(radius * 2, radius * 2))
                Color(0.88, 0.92, 0.98, 1)
                Line(circle=(sx, sy, radius), width=1)

            if self.gesture and self.mode in ("planet", "star"):
                sx, sy = self.gesture["start"]
                ex, ey = self.gesture["current"]
                Color(0.35, 0.9, 1, 0.95)
                Line(points=[sx, sy, ex, ey], width=2)
                Line(circle=(sx, sy, 7), width=1.2)
                Line(points=[ex - 6, ey - 6, ex + 6, ey + 6], width=1.2)
                Line(points=[ex - 6, ey + 6, ex + 6, ey - 6], width=1.2)


    def body_at_screen(self, sx, sy):
        for body in reversed(self.system.bodies):
            bx, by = self.world_to_screen(body.x, body.y)
            if math.hypot(sx-bx, sy-by) <= max(18, body.radius*self.zoom+8):
                return body
        return None

    def open_body_editor(self, body):
        panel = GridLayout(cols=2, spacing=6, padding=10, size_hint_y=None)
        panel.bind(minimum_height=panel.setter("height"))
        fields = {}
        values = {
            "Масса": ("mass", body.mass),
            "Радиус": ("radius", body.radius),
            "Скорость X": ("vx", body.vx),
            "Скорость Y": ("vy", body.vy),
            "Вращение": ("omega", body.omega),
            "Прочность": ("material_strength", body.material_strength),
        }
        if body.kind == "star":
            values["Температура, K"] = ("temperature_k", body.temperature_k)
        for label, (key, value) in values.items():
            panel.add_widget(Label(text=label, size_hint_y=None, height="40dp"))
            field = TextInput(text=str(value), multiline=False, input_filter="float",
                              size_hint_y=None, height="40dp")
            fields[key] = field
            panel.add_widget(field)
        panel.add_widget(Label(text="Плотность (расчётная)", size_hint_y=None, height="40dp"))
        density_label = Label(text=f"{body.density:.4g}", size_hint_y=None, height="40dp")
        panel.add_widget(density_label)
        actions = BoxLayout(size_hint_y=None, height="46dp", spacing=6)
        save = Button(text="Применить")
        cancel = Button(text="Отмена")
        actions.add_widget(save)
        actions.add_widget(cancel)
        panel.add_widget(actions)
        popup = Popup(title=f"Параметры: {body.name}", content=panel,
                      size_hint=(0.92, 0.88), auto_dismiss=False)
        was_paused = self.paused
        self.paused = True
        popup.bind(on_dismiss=lambda *_: setattr(self, "paused", was_paused))
        def apply_changes(_button):
            try:
                new_values = {key: float(field.text) for key, field in fields.items()}
                if new_values["mass"] <= 0 or new_values["radius"] < 1:
                    raise ValueError("Масса > 0, радиус >= 1")
                if new_values["material_strength"] < 0:
                    raise ValueError("Прочность не может быть отрицательной")
                if "temperature_k" in new_values and new_values["temperature_k"] <= 0:
                    raise ValueError("Температура должна быть положительной")
                for key, value in new_values.items():
                    setattr(body, key, value)
                body.density = body.mass / (math.pi * body.radius**2)
                if body.kind == "star":
                    body.color = blackbody_color(body.temperature_k)
                body.trail = [(body.x, body.y)]
                popup.dismiss()
                self.redraw()
            except ValueError as exc:
                density_label.text = str(exc)
        save.bind(on_release=apply_changes)
        cancel.bind(on_release=lambda *_: popup.dismiss())
        popup.open()

    def set_mode(self, mode):
        self.mode = mode
        self.gesture = None
        self.redraw()

    def zoom_by(self, factor):
        self.zoom = max(0.2, min(4.0, self.zoom * factor))
        self.redraw()

    def on_touch_down(self, touch):
        if not self.collide_point(*touch.pos):
            return super().on_touch_down(touch)
        if self.mode == "edit":
            body = self.body_at_screen(*touch.pos)
            if body is not None:
                self.open_body_editor(body)
            return True
        if self.mode == "camera":
            self.gesture = {"uid": touch.uid, "last": touch.pos}
        else:
            self.gesture = {
                "uid": touch.uid,
                "start": touch.pos,
                "current": touch.pos
            }
        touch.grab(self)
        self.redraw()
        return True

    def on_touch_move(self, touch):
        if not self.gesture or self.gesture.get("uid") != touch.uid:
            return super().on_touch_move(touch)
        if self.mode == "camera":
            last_x, last_y = self.gesture["last"]
            self.camera_x += touch.x - last_x
            self.camera_y += touch.y - last_y
            self.gesture["last"] = touch.pos
        else:
            self.gesture["current"] = touch.pos
        self.redraw()
        return True

    def on_touch_up(self, touch):
        if not self.gesture or self.gesture.get("uid") != touch.uid:
            return super().on_touch_up(touch)
        gesture = self.gesture
        self.gesture = None
        if touch.grab_current is self:
            touch.ungrab(self)

        if self.mode in ("planet", "star") and len(self.system.bodies) < MAX_BODIES:
            start_x, start_y = gesture["start"]
            end_x, end_y = touch.pos
            wx, wy = self.screen_to_world(start_x, start_y)
            vx = (end_x - start_x) / self.zoom * LAUNCH_SCALE
            vy = (end_y - start_y) / self.zoom * LAUNCH_SCALE
            dragged = math.hypot(end_x - start_x, end_y - start_y) > 8
            if not dragged:
                vx = vy = 0.0

            if self.mode == "star":
                body = Body(wx, wy, vx, vy, 1500, 18,
                            (255, 205, 105), "STAR", kind="star")
            else:
                number = 1 + sum(b.kind == "planet" for b in self.system.bodies)
                body = Body(wx, wy, vx, vy, 15, 7,
                            (105, 190, 255), f"P{number}", kind="planet")
            self.system.add_body(body)
            # Open the editor immediately after placement so initial physical
            # parameters can be configured before the simulation resumes.
            self.open_body_editor(body)
        self.redraw()
        return True


class GravityApp(App):
    def build(self):
        self.title = "N-Body Gravity"
        root = BoxLayout(orientation="vertical", spacing=3, padding=4)

        tools = BoxLayout(size_hint_y=None, height="46dp", spacing=3)
        for title, mode in [("Планета", "planet"), ("Звезда", "star"),
                            ("Камера", "camera"), ("Параметры", "edit")]:
            button = Button(text=title)
            button.bind(on_release=lambda _btn, m=mode: self.view.set_mode(m))
            tools.add_widget(button)
        root.add_widget(tools)

        self.view = SpaceView()
        root.add_widget(self.view)

        bar = BoxLayout(size_hint_y=None, height="48dp", spacing=3)
        self.status = Label(text="Загрузка симуляции", size_hint_x=1.5)
        bar.add_widget(self.status)
        controls = [
            ("−", lambda: self.view.zoom_by(1 / 1.25)),
            ("+", lambda: self.view.zoom_by(1.25)),
            ("Столк.", self.toggle_collisions),
            ("Пауза", self.toggle_pause),
            ("Следы", self.toggle_trails),
            ("Сброс", self.reset),
        ]
        for title, callback in controls:
            button = Button(text=title, size_hint_x=None, width="64dp")
            button.bind(on_release=lambda _btn, cb=callback: cb())
            bar.add_widget(button)
        root.add_widget(bar)
        Clock.schedule_interval(self.refresh_status, 0.5)
        return root

    def toggle_pause(self):
        self.view.paused = not self.view.paused

    def toggle_collisions(self):
        self.view.system.collisions = not self.view.system.collisions

    def toggle_trails(self):
        self.view.show_trails = not self.view.show_trails
        self.view.redraw()

    def reset(self):
        self.view.system = demo_system()
        self.view.elapsed = 0.0
        self.view.camera_x = self.view.camera_y = 0.0
        self.view.zoom = 1.0

    def refresh_status(self, dt):
        state = "пауза" if self.view.paused else "работает"
        mode = {"planet": "планета", "star": "звезда", "camera": "камера",
                "edit": "параметры"}[self.view.mode]
        collisions = "столкновения ВКЛ" if self.view.system.collisions else "столкновения ВЫКЛ"
        self.status.text = (
            f"{len(self.view.system.bodies)} тел | {mode} | {collisions} | "
            f"{state} | t={self.view.elapsed:.1f}"
        )


if __name__ == "__main__":
    GravityApp().run()
