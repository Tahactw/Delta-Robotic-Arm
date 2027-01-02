"""Deterministic articulated Delta Robot scene-3 reveal render (presentation only).
Real character motion: platform follows a descend/sway/rise path; the three
upper arms rotate and forearm rods stay connected base->elbow->platform.
Not a simulation, not measured, no sim-to-real claim."""
import math, subprocess, sys
from PIL import Image, ImageDraw, ImageFont
W,H,FPS,DUR=720,1280,30,8.0
SS=2
def font(sz,bold=True):
    for p in ["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"]:
        try:return ImageFont.truetype(p,sz*SS)
        except:pass
    return ImageFont.load_default()
def ease(t): t=max(0,min(1,t)); return t*t*(3-2*t)
def lerp(a,b,t): return a+(b-a)*t
def platform(t):
    # keyframes (time,x,y) in 720x1280 space
    keys=[(0,360,560),(2.4,360,560),(4.0,330,820),(5.2,470,760),(6.4,470,700),(7.4,360,560),(8.0,360,560)]
    for (t0,x0,y0),(t1,x1,y1) in zip(keys,keys[1:]):
        if t<=t1:
            u=ease((t-t0)/(t1-t0)); return lerp(x0,x1,u),lerp(y0,y1,u)
    return keys[-1][1:]
# base anchors + platform anchor offsets (isometric-ish)
BASE=[(245,325),(475,325),(360,290)]
POFF=[(-85,-10),(85,-10),(0,-28)]
ELBOW_DIR=[(-1,0.55),(1,0.55),(0,-0.2)]
def frame(t):
    img=Image.new("RGB",(W*SS,H*SS),(232,238,244)); d=ImageDraw.Draw(img,"RGBA")
    S=lambda x,y:(x*SS,y*SS)
    # floor + conveyor
    d.polygon([S(40,980),S(680,980),S(720,1180),S(0,1180)],fill=(205,214,222))
    d.polygon([S(70,900),S(650,900),S(690,1010),S(30,1010)],fill=(105,112,122))
    for i in range(9):
        x=90+i*68; d.line([S(x,905),S(x-18,1005)],fill=(140,148,158),width=3*SS)
    # boxes
    for i,(c,x) in enumerate([((217,31,31),150),((26,166,64),300),((26,77,230),450)]):
        d.rounded_rectangle([S(x,1015),S(x+120,1105)],radius=8*SS,fill=c)
        d.rectangle([S(x+12,1027),S(x+108,1052)],fill=tuple(min(255,v+45) for v in c))
    # gantry
    for x in (105,615):
        d.line([S(x,250),S(x,980)],fill=(45,50,56),width=16*SS)
        d.rectangle([S(x-42,965),S(x+42,992)],fill=(45,50,56))
    d.line([S(90,250),S(630,250)],fill=(45,50,56),width=18*SS)
    # title
    d.rectangle([S(0,0),S(W,150)],fill=(12,16,24))
    d.text(S(48,38),"Delta Robot",font=font(52),fill=(255,255,255))
    d.text(S(48,102),"Scene 3 - reveal: three arms, one platform",font=font(25,False),fill=(170,200,230))
    px,py=platform(t)
    # arms
    for i in range(3):
        bx,by=BASE[i]; tx,ty=px+POFF[i][0],py+POFF[i][1]
        # elbow: fixed-length upper arm rotated toward platform displacement
        ang=math.atan2(ty-by,tx-bx); base_ang=math.atan2(560+POFF[i][1]-by,360+POFF[i][0]-bx)
        a=base_ang+(ang-base_ang)*0.75; L=185 if i<2 else 150
        ex,ey=bx+L*math.cos(a),by+L*math.sin(a)
        # sequential glow highlight 0.4-2.8s
        glow=max(0,1-abs(t-(0.7+i*0.7))/0.55) if t<3.2 else 0
        if glow>0:
            for wd,al in [(26,int(70*glow)),(16,int(110*glow))]:
                d.line([S(bx,by),S(ex,ey)],fill=(255,190,40,al),width=wd*SS)
                d.line([S(ex,ey),S(tx,ty)],fill=(255,190,40,al),width=(wd-6)*SS)
        # upper arm
        d.line([S(bx,by),S(ex,ey)],fill=(30,34,40),width=17*SS)
        d.line([S(bx,by),S(ex,ey)],fill=(245,200,35),width=9*SS)
        # forearm parallelogram rods
        dx,dy=tx-ex,ty-ey; n=math.hypot(dx,dy) or 1; ox,oy=-dy/n*13,dx/n*13
        for s in (-1,1):
            d.line([S(ex+ox*s,ey+oy*s),S(tx+ox*s,ty+oy*s)],fill=(70,78,88),width=6*SS)
        for (x,y,r,c) in [(bx,by,17,(30,34,40)),(ex,ey,15,(30,34,40)),(tx,ty,11,(30,34,40))]:
            d.ellipse([S(x-r,y-r),S(x+r,y+r)],fill=c)
    # base disc + motor
    d.ellipse([S(235,272),S(485,352)],fill=(245,200,35),outline=(30,34,40),width=5*SS)
    d.rounded_rectangle([S(310,205),S(410,285)],radius=14*SS,fill=(30,34,40))
    # moving platform + suction cup + cube when low/carrying
    carrying=4.0<=t<=6.4
    d.ellipse([S(px-105,py-30),S(px+105,py+30)],fill=(245,200,35),outline=(30,34,40),width=5*SS)
    d.polygon([S(px-26,py+24),S(px+26,py+24),S(px+42,py+66),S(px-42,py+66)],fill=(30,34,40))
    if carrying:
        d.rounded_rectangle([S(px-34,py+66),S(px+34,py+134)],radius=6*SS,fill=(26,166,64))
    # caption band
    d.rectangle([S(0,1160),S(W,1280)],fill=(12,16,24))
    cap="Motors stay put. The platform stays light." if t>=2.4 else "Three light arms. One moving platform."
    d.text(S(36,1202),cap,font=font(24),fill=(255,220,120))
    return img.resize((W,H),Image.LANCZOS)
out=sys.argv[1] if len(sys.argv)>1 else "scene3_reveal_a3.mp4"
p=subprocess.Popen(["ffmpeg","-y","-v","error","-f","rawvideo","-pix_fmt","rgb24","-s",f"{W}x{H}","-r",str(FPS),"-i","-","-an","-c:v","libx264","-pix_fmt","yuv420p","-crf","20","-movflags","+faststart",out],stdin=subprocess.PIPE)
for i in range(int(FPS*DUR)):
    p.stdin.write(frame(i/FPS).tobytes())
p.stdin.close(); p.wait(); print(out,"rc",p.returncode)
