"""Android touch UI. Uses the same pure-Python physics engine as desktop_app.py."""
from kivy.app import App
from kivy.clock import Clock
from kivy.graphics import Color, Ellipse, Line, Rectangle
from kivy.uix.boxlayout import BoxLayout
from kivy.uix.button import Button
from kivy.uix.label import Label
from kivy.uix.widget import Widget
from nbody.core import Body, demo_system, MAX_BODIES

class SpaceView(Widget):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.system=demo_system(); self.paused=False; self.show_trails=True; self.elapsed=0.0
        Clock.schedule_interval(self.update, 1/60)
        self.bind(pos=self.redraw,size=self.redraw)
    def update(self, dt):
        dt=min(dt,0.04)
        if not self.paused:
            for _ in range(2):
                self.system.step(dt/2, max(1,self.width), max(1,self.height))
                self.elapsed += dt/2
        self.redraw()
    def world_to_local(self,x,y):
        return self.center_x+x, self.center_y+y
    def redraw(self,*_):
        self.canvas.clear()
        with self.canvas:
            Color(0.027,0.043,0.09,1); Rectangle(pos=self.pos,size=self.size)
            Color(0.09,0.14,0.23,1)
            spacing=50
            x0=int(self.x//spacing)*spacing
            y0=int(self.y//spacing)*spacing
            for x in range(x0,int(self.right)+spacing,spacing): Line(points=[x,self.y,x,self.top],width=.5)
            for y in range(y0,int(self.top)+spacing,spacing): Line(points=[self.x,y,self.right,y],width=.5)
            if self.show_trails:
                for b in self.system.bodies:
                    if len(b.trail)>1:
                        Color(*(c/255 for c in b.color),.65)
                        pts=[]
                        for x,y in b.trail[::max(1,len(b.trail)//250)]:
                            lx,ly=self.world_to_local(x,y); pts.extend([lx,ly])
                        if len(pts)>=4: Line(points=pts,width=1)
            for b in self.system.bodies:
                lx,ly=self.world_to_local(b.x,b.y)
                Color(*(c/255 for c in b.color),1)
                Ellipse(pos=(lx-b.radius,ly-b.radius),size=(2*b.radius,2*b.radius))
                Color(.88,.92,.98,1); Line(circle=(lx,ly,b.radius),width=1)
    def on_touch_down(self,touch):
        if self.collide_point(*touch.pos):
            x=touch.x-self.center_x; y=touch.y-self.center_y
            if len(self.system.bodies)<MAX_BODIES:
                self.system.add_body(Body(x,y,0,0,15,7,(135,205,255),f"B{len(self.system.bodies)}"))
            return True
        return super().on_touch_down(touch)

class GravityApp(App):
    def build(self):
        self.title="N-Body Gravity"
        root=BoxLayout(orientation="vertical",spacing=4,padding=6)
        self.view=SpaceView()
        root.add_widget(self.view)
        bar=BoxLayout(size_hint_y=None,height="54dp",spacing=4)
        self.status=Label(text="4 тела | касание поля — добавить тело",size_hint_x=1)
        bar.add_widget(self.status)
        for title,fn in [("Пауза",self.toggle_pause),("Следы",self.toggle_trails),("Сброс",self.reset)]:
            btn=Button(text=title,size_hint_x=None,width="86dp")
            btn.bind(on_release=lambda _b,cb=fn:cb())
            bar.add_widget(btn)
        root.add_widget(bar)
        Clock.schedule_interval(self.refresh_status,.5)
        return root
    def toggle_pause(self):
        self.view.paused=not self.view.paused
    def toggle_trails(self):
        self.view.show_trails=not self.view.show_trails
    def reset(self):
        self.view.system=demo_system(); self.view.elapsed=0
    def refresh_status(self,dt):
        state="пауза" if self.view.paused else "работает"
        self.status.text=f"{len(self.view.system.bodies)} тел | {state} | t={self.view.elapsed:.1f}"

if __name__=="__main__":
    GravityApp().run()