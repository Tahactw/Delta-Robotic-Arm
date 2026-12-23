#!/usr/bin/env python3
"""Vision-guided dynamic pick & place. Control uses camera detections only;
ground-truth cube names are used solely to address the suction plugin and
to score the result at the end."""
import os, sys, time, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from kinematics import ik
import cv2
from gz.transport13 import Node
from gz.msgs10.vector3d_pb2 import Vector3d
from gz.msgs10.stringmsg_pb2 import StringMsg
from gz.msgs10.double_pb2 import Double
from gz.msgs10.pose_v_pb2 import Pose_V
from gz.msgs10.image_pb2 import Image
from gz.sim8 import Server, ServerConfig

ap = argparse.ArgumentParser()
ap.add_argument('--seed', type=int, default=7)
ap.add_argument('--cubes', type=int, default=6)
ap.add_argument('--belt', type=float, default=0.10)
ap.add_argument('--max-sim', type=float, default=70)
ap.add_argument('--video', default='results/delta_gazebo.mp4')
args = ap.parse_args()

# ---- vision calibration: overhead cam at (-0.05,0,0.95), cube-top z=0.22
# fov 1.15 rad, 640x480 -> focal px, metres/px at cube-top plane
F = 320/np.tan(1.15/2); SCALE = (1.05-0.22)/F
CAMX = -0.55
def px_to_world(u, v):
    # verified against rendered frame: image +u -> world +x, +v -> world +y
    return CAMX - (v-240)*SCALE, -(u-320)*SCALE
HSV = {'red':[((0,90,60),(8,255,255)),((168,90,60),(180,255,255))],
       'green':[((38,70,50),(88,255,255))],
       'blue':[((95,90,50),(130,255,255))]}
def detect(frame):
    hsv = cv2.cvtColor(frame, cv2.COLOR_BGR2HSV); out=[]
    for color, ranges in HSV.items():
        mask=None
        for lo,hi in ranges:
            m=cv2.inRange(hsv, np.array(lo), np.array(hi))
            mask=m if mask is None else mask|m
        mask=cv2.morphologyEx(mask, cv2.MORPH_OPEN, np.ones((3,3),np.uint8))
        cnts,_=cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        for c in cnts:
            a=cv2.contourArea(c)
            if a<180 or a>6000: continue
            M=cv2.moments(c)
            if M['m00']==0: continue
            u,v=M['m10']/M['m00'], M['m01']/M['m00']
            x,y=px_to_world(u,v)
            if -0.58<x<0.58 and abs(y)<0.11:
                out.append(dict(color=color,x=x,y=y,u=u,v=v,area=a))
    return out

frames={'main':None,'vision':None}
def img_cb(key):
    def cb(msg):
        a=np.frombuffer(msg.data, np.uint8).reshape(msg.height, msg.width, 3)
        frames[key]=cv2.cvtColor(a, cv2.COLOR_RGB2BGR).copy()
    return cb

node=Node()
node.subscribe(Image, '/main_cam', img_cb('main'))
node.subscribe(Image, '/vision_cam', img_cb('vision'))
poses={}
def pose_cb(msg):
    for p in msg.pose: poses[p.name]=(p.position.x,p.position.y,p.position.z)
node.subscribe(Pose_V, '/world/delta_world/pose/info', pose_cb)
pub_q=node.advertise('/delta/joint_cmd', Vector3d)
pub_s=node.advertise('/delta/suction', StringMsg)
pub_belt=node.advertise('/model/conveyor/link/belt/track_cmd_vel', Double)

cfg=ServerConfig(); cfg.set_sdf_file('worlds/pickplace.sdf')
server=Server(cfg)
DT=0.001; CHUNK=50  # 0.05 s sim per chunk
sim_t=0.0
def step(n=CHUNK):
    global sim_t
    server.run(True, n, False); sim_t += n*DT

def send_q(p):
    q,_=ik(np.asarray(p,float)); m=Vector3d(); m.x,m.y,m.z=q; pub_q.publish(m)
def suction(name):
    m=StringMsg(); m.data=name; pub_s.publish(m)
def belt(v):
    m=Double(); m.data=v; pub_belt.publish(m)

# video writer (frames grabbed from main camera sensor)
writer=None; last_frame_t=-1; hud=[]; frame_count=0
def record(status, counts):
    global writer,last_frame_t
    if frames['main'] is None or sim_t-last_frame_t<1/30: return
    last_frame_t=sim_t
    f=frames['main'].copy()
    if frames['vision'] is not None:
        inset=cv2.resize(frames['vision'],(360,270))
        for d in detect(frames['vision']):
            cv2.circle(inset,(int(d['u']*360/640),int(d['v']*270/480)),8,(0,255,255),2)
            cv2.putText(inset,d['color'],(int(d['u']*360/640)+10,int(d['v']*270/480)),
                        cv2.FONT_HERSHEY_SIMPLEX,.45,(0,255,255),1)
        f[10:280,910:1270]=inset
        cv2.rectangle(f,(910,10),(1270,280),(255,255,255),2)
    cv2.rectangle(f,(0,668),(1280,720),(20,20,20),-1)
    cv2.putText(f,f"DELTA ROBOT - Gazebo dynamic  t={sim_t:5.1f}s  belt={args.belt*1000:.0f}mm/s  {status}",
                (16,692),cv2.FONT_HERSHEY_SIMPLEX,.62,(255,255,255),2)
    cv2.putText(f,f"R {counts['red']}  G {counts['green']}  B {counts['blue']}",
                (1080,692),cv2.FONT_HERSHEY_SIMPLEX,.62,(0,255,255),2)
    if writer is None:
        os.makedirs(os.path.dirname(args.video),exist_ok=True)
        writer=cv2.VideoWriter(args.video,cv2.VideoWriter_fourcc(*'mp4v'),30,(1280,720))
    global frame_count
    while frame_count < sim_t*30:
        writer.write(f); frame_count+=1

HOME=np.array([0.,0.,0.34])
BOX={'red':np.array([-0.115,-0.165,0.36]),'green':np.array([0.,-0.165,0.36]),
     'blue':np.array([0.115,-0.165,0.36])}
SLOTS=[np.array([-0.018,-0.005,0.]),np.array([0.016,0.012,0.])]
def move(p0,p1,status,counts,vmax=0.45):
    p0,p1=np.asarray(p0,float),np.asarray(p1,float)
    dist=np.linalg.norm(p1-p0); T=max(0.35,1.875*dist/vmax)
    t0=sim_t
    while sim_t-t0<T:
        s=min((sim_t-t0)/T,1.0); k=10*s**3-15*s**4+6*s**5  # minimum jerk
        send_q(p0+(p1-p0)*k); step(); record(status,counts)
    send_q(p1); return p1
def dwell(T,status,counts,p=None,drift=0.0):
    t0=sim_t; p=np.asarray(p,float) if p is not None else None
    while sim_t-t0<T:
        if p is not None:
            q=p.copy(); q[0]+=drift*(sim_t-t0); send_q(q)
        step(); record(status,counts)
    return p+np.array([drift*T,0,0]) if p is not None else None

counts={'red':0,'green':0,'blue':0}
events=[]; picked=set()
# warm up, start belt
send_q(HOME); belt(args.belt)
for _ in range(20): step(); belt(args.belt); record('starting',counts)
pos=HOME.copy(); cube_idx=0
colors=['red','green','blue']
# cube model names follow spawn order in gen_world (scoring/suction addressing)
name_of=lambda i: f"cube_{i}_{colors[i%3]}"
while sum(counts.values())<args.cubes and sim_t<args.max_sim:
    # wait for next cube (in spawn order) to enter pick window, vision only
    target=None; vel_est=args.belt; last=None; last_t=None
    while sim_t<args.max_sim:
        step(); belt(args.belt); record('tracking',counts)
        if frames['vision'] is None: continue
        dets=[d for d in detect(frames['vision']) if d['color']==colors[cube_idx%3]]
        # nearest to expected approach: largest x still left of window end
        dets=[d for d in dets if d['x']<0.16]
        if not dets: continue
        d=max(dets,key=lambda d:d['x'])
        if last is not None and sim_t>last_t:
            v=(d['x']-last)/(sim_t-last_t)
            if 0.02<v<0.3: vel_est=0.6*vel_est+0.4*v
        last,last_t=d['x'],sim_t
        if d['x']>-0.19:
            target=d; break
    if target is None: break
    color=target['color']
    # intercept: descend takes ~0.55 s; aim ahead of cube
    ix=target['x']+vel_est*1.35; iy=target['y']
    events.append(dict(cube=cube_idx,color=color,detect_x=target['x'],y=iy,vel=vel_est,t=sim_t))
    print(f"[{sim_t:.1f}] pick {color} #{cube_idx} at x={target['x']:.3f} y={iy:.3f} v={vel_est:.3f}",flush=True)
    pos=move(pos,[ix-vel_est*0.55,iy,0.34],f'to {color}',counts)
    pos=move(pos,[ix,iy,0.262],f'descend {color}',counts,vmax=0.25)
    suction(name_of(cube_idx))
    pos=dwell(0.15,f'grip {color}',counts,p=pos,drift=vel_est)
    pos=move(pos,[pos[0],pos[1],0.36],f'lift {color}',counts,vmax=0.35)
    slot=BOX[color]+SLOTS[counts[color]%2]
    pos=move(pos,slot,f'carry {color}',counts,vmax=0.40)
    pos=move(pos,slot+[0,0,-0.040],f'place {color}',counts,vmax=0.18)
    suction('')
    dwell(0.35,f'release {color}',counts,p=pos)
    counts[color]+=1; cube_idx+=1
    pos=move(pos,HOME,'home',counts,vmax=0.45)
dwell(1.0,'done',counts,p=pos)
if writer: writer.release()
final={}
for i in range(args.cubes):
    nm=name_of(i); c=colors[i%3]
    if nm in poses:
        x,y,z=poses[nm]; bx,by,_=BOX[c]
        final[nm]=dict(pos=[x,y,z],in_correct_box=bool(abs(x-bx)<0.047 and abs(y-by)<0.047 and 0.21<z<0.34))
res=dict(counts=counts,sorted=sum(counts.values()),cubes=args.cubes,belt=args.belt,
         seed=args.seed,sim_time=sim_t,events=events,final=final,
         verified=sum(1 for v in final.values() if v['in_correct_box']))
json.dump(res,open('results/run_result.json','w'),indent=1)
print(json.dumps(res,indent=1))
sys.stdout.flush(); os._exit(0)  # gz Server destructor aborts on this VM
