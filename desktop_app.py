"""Desktop Pygame interface for the shared N-body physics engine."""
import sys, math
import pygame
from nbody.core import Body, NBodySystem, demo_system, MAX_BODIES

W, H = 1280, 800
BG=(7,11,25); GRID=(23,34,57); WHITE=(226,235,250); MUTED=(133,153,183)
CYAN=(75,211,235); PANEL=(12,20,39); ACCENT=(139,111,255)

def main():
    pygame.init()
    screen=pygame.display.set_mode((W,H), pygame.RESIZABLE)
    pygame.display.set_caption("N-Body Gravity Simulator")
    clock=pygame.time.Clock(); font=pygame.font.SysFont("arial",18); small=pygame.font.SysFont("arial",14)
    system=demo_system(); paused=False; trails=True; scale=1.0; zoom=1.0
    cam=[W/2,H/2]; drag=False; last=(0,0); sim_time=0.0
    running=True
    while running:
        dt=min(clock.tick(60)/1000,0.04)
        width,height=screen.get_size()
        for e in pygame.event.get():
            if e.type==pygame.QUIT: running=False
            elif e.type==pygame.KEYDOWN:
                if e.key==pygame.K_ESCAPE: running=False
                elif e.key==pygame.K_SPACE: paused=not paused
                elif e.key==pygame.K_r: system=demo_system(); sim_time=0
                elif e.key==pygame.K_t: trails=not trails
                elif e.key==pygame.K_c: system.collisions=not system.collisions
                elif e.key==pygame.K_b: system.boundary={"none":"reflect","reflect":"wrap","wrap":"none"}[system.boundary]
                elif e.key in (pygame.K_EQUALS,pygame.K_PLUS,pygame.K_KP_PLUS): scale=min(4,scale*1.25)
                elif e.key in (pygame.K_MINUS,pygame.K_KP_MINUS): scale=max(.1,scale/1.25)
                elif e.key==pygame.K_n and len(system.bodies)<MAX_BODIES:
                    mx,my=pygame.mouse.get_pos()
                    system.add_body(Body((mx-cam[0])/zoom,(my-cam[1])/zoom,0,0,15,7,(135,205,255),f"B{len(system.bodies)}"))
                elif e.key==pygame.K_s: system.save_json("nbody-scene.json")
                elif e.key==pygame.K_l:
                    try: system=NBodySystem.load_json("nbody-scene.json")
                    except (OSError,ValueError,KeyError): pass
            elif e.type==pygame.MOUSEBUTTONDOWN:
                if e.button==1: drag=True; last=e.pos
                elif e.button==3 and len(system.bodies)<MAX_BODIES:
                    system.add_body(Body((e.pos[0]-cam[0])/zoom,(e.pos[1]-cam[1])/zoom,0,0,15,7,(135,205,255),f"B{len(system.bodies)}"))
                elif e.button==4: zoom=min(3,zoom*1.1)
                elif e.button==5: zoom=max(.2,zoom/1.1)
            elif e.type==pygame.MOUSEBUTTONUP and e.button==1: drag=False
            elif e.type==pygame.MOUSEMOTION and drag:
                cam[0]+=e.pos[0]-last[0]; cam[1]+=e.pos[1]-last[1]; last=e.pos
            elif e.type==pygame.MOUSEWHEEL: zoom=max(.2,min(3,zoom*(1.1 if e.y>0 else 1/1.1)))
        if not paused:
            for _ in range(2): system.step(dt*scale/2); sim_time+=dt*scale/2
        screen.fill(BG); step=max(24,int(50*zoom))
        ox,oy=int(cam[0])%step,int(cam[1])%step
        for x in range(ox,width,step): pygame.draw.line(screen,GRID,(x,0),(x,height))
        for y in range(oy,height,step): pygame.draw.line(screen,GRID,(0,y),(width,y))
        def pos(x,y): return int(cam[0]+x*zoom),int(cam[1]+y*zoom)
        if trails:
            for b in system.bodies:
                pts=[pos(x,y) for x,y in b.trail[::max(1,len(b.trail)//500)]]
                if len(pts)>1: pygame.draw.lines(screen,tuple(max(25,c//2) for c in b.color),False,pts,1)
        for b in system.bodies:
            p=pos(b.x,b.y); r=max(2,int(b.radius*zoom))
            pygame.draw.circle(screen,b.color,p,r); pygame.draw.circle(screen,WHITE,p,r,1)
            screen.blit(small.render(b.name,True,MUTED),(p[0]+r+4,p[1]-8))
        pygame.draw.rect(screen,PANEL,(14,14,350,170),border_radius=10)
        lines=[("N-BODY / GRAVITY LAB",CYAN), (f"Тел: {len(system.bodies)}/{MAX_BODIES}",WHITE),
               (f"Модельное время: {sim_time:.1f}",WHITE),
               ("ПАУЗА" if paused else "СИМУЛЯЦИЯ",ACCENT if paused else (125,225,175)),
               (f"Столкновения: {'ВКЛ' if system.collisions else 'ВЫКЛ'}",WHITE),
               (f"Границы: {system.boundary} | скорость x{scale:.2f}",MUTED)]
        for i,(txt,col) in enumerate(lines): screen.blit(font.render(txt,True,col),(28,25+i*25))
        pygame.draw.rect(screen,PANEL,(14,height-43,width-28,30),border_radius=7)
        screen.blit(small.render("SPACE пауза | ПКМ/N добавить | ЛКМ перемещение | колесо масштаб | T следы | C столкновения | B границы | S сохранить | L загрузить | R сброс",True,MUTED),(24,height-36))
        pygame.display.flip()
    pygame.quit()

if __name__=="__main__": main()