#!/usr/bin/env python3
"""Vision-guided dynamic pick & place. Control uses camera detections only;
ground-truth cube names are used solely to address the suction plugin and
to score the result at the end."""
import os, sys, time, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from kinematics import ik
from control import PathSegment, move_duration, ActuatorModel
import scenario as sc_mod
import cv2
from gz.transport13 import Node
from gz.msgs10.vector3d_pb2 import Vector3d
from gz.msgs10.stringmsg_pb2 import StringMsg
from gz.msgs10.double_pb2 import Double
from gz.msgs10.pose_v_pb2 import Pose_V
from gz.msgs10.image_pb2 import Image
from gz.sim8 import Server, ServerConfig

ap = argparse.ArgumentParser()
ap.add_argument('--seed', type=int, default=None)
ap.add_argument('--cubes', type=int, default=None)
ap.add_argument('--belt', type=float, default=None)
ap.add_argument('--max-sim', type=float, default=None)
ap.add_argument('--video', default='results/delta_gazebo.mp4')
ap.add_argument('--no-video', action='store_true',
                help='skip video recording (sweep runs)')
ap.add_argument('--vision-realism', action='store_true',
                help='apply deterministic camera realism (noise/blur/'
                     'vignette/exposure) to vision frames; '
                     'or VISION_REALISM=1')
ap.add_argument('--control-realism', action='store_true',
                help='apply actuator realism (delay/deadband/rate/'
                     'lag/quantization) to joint commands; '
                     'or CONTROL_REALISM=1')
args = ap.parse_args()
# Scenario (#6): env-driven, defaults = validated seed-7 scene
# (6 cubes, 100 mm/s, 50 g, 40 mm, 3 colours, 70 s budget).
_env = dict(os.environ)
if args.seed is not None: _env['SEED'] = str(args.seed)
if args.cubes is not None: _env['CUBES'] = str(args.cubes)
if args.belt is not None: _env['BELT_SPEED'] = str(args.belt)
SC = sc_mod.Scenario(_env)
args.seed, args.cubes, args.belt = SC.seed, SC.cubes, SC.belt_speed
if args.max_sim is None: args.max_sim = SC.max_sim_time()

# ---- vision: gazebo-dynamic/scripts/vision.py (issue #4 port).
# Same calibration the inline detector was verified with on seeds
# 7/42: overhead cam (-0.55,0,1.05), 640x480, hfov 1.15, 40 mm cubes,
# cube-top z=0.22, x = -0.55-(v-240)*SCALE, y = -(u-320)*SCALE.
# detect() adds the shape/size gate; Tracker gives persistent IDs and
# a least-squares velocity; RunMetrics logs measured numbers per run.
from vision import detect as _detect, detect_timed, Tracker, RunMetrics, \
    select_target, HSV_RANGES, apply_camera_realism
VISION_REALISM = args.vision_realism or os.environ.get('VISION_REALISM') == '1'
_realism_frame = [0]
# 4-colour scenarios (#6) add yellow; default 3-colour detection
# ranges are untouched so validated seed 7/42 runs cannot change.
_HSV = None
if SC.n_colors == 4:
    _HSV = {c: list(r) for c, r in HSV_RANGES.items()}
    _HSV['yellow'] = [((18, 90, 60), (35, 255, 255))]
def detect(frame):
    # Belt window only, as before: cubes on the conveyor, not the bins.
    return [d for d in _detect(frame, _HSV)
            if -0.58 < d['x'] < 0.58 and abs(d['y']) < 0.11]
tracker = Tracker(initial_vx=args.belt)
metrics = RunMetrics()
# Tracker/metrics update on every new vision frame, including during
# pick moves (record() calls this). Before, the tracker only updated
# in the wait loop, so it was blind for the whole ~4.5 s pick cycle
# and the next cube was first seen already at the pick window /
# camera edge, where a merged/rejected blob starved selection and
# the cube crossed the view unpicked (seed 7 gate failure).
_vision_cache = {'frame_id': None, 'dets': []}
def update_vision():
    frame = frames['vision']
    if frame is None:
        return []
    if id(frame) == _vision_cache['frame_id']:
        return _vision_cache['dets']  # same frame: no double update
    if VISION_REALISM:
        _realism_frame[0] += 1
        frame = apply_camera_realism(frame, seed=args.seed * 100000 + _realism_frame[0])
    dets_all, latency_ms = detect_timed(frame, _HSV)
    dets = [d for d in dets_all
            if -0.58 < d['x'] < 0.58 and abs(d['y']) < 0.11]
    tracker.update(dets, sim_t)
    metrics.add_frame(dets, latency_ms=latency_ms, t=sim_t)
    _vision_cache.update(frame_id=id(frame), dets=dets)
    return dets

frames={'main':None,'vision':None,'closeup':None}
def img_cb(key):
    def cb(msg):
        a=np.frombuffer(msg.data, np.uint8).reshape(msg.height, msg.width, 3)
        frames[key]=cv2.cvtColor(a, cv2.COLOR_RGB2BGR).copy()
    return cb

node=Node()
node.subscribe(Image, '/main_cam', img_cb('main'))
node.subscribe(Image, '/vision_cam', img_cb('vision'))
node.subscribe(Image, '/closeup_cam', img_cb('closeup'))
poses={}
def pose_cb(msg):
    for p in msg.pose: poses[p.name]=(p.position.x,p.position.y,p.position.z)
node.subscribe(Pose_V, '/world/delta_world/pose/info', pose_cb)
pub_q=node.advertise('/delta/joint_cmd', Vector3d)
pub_s=node.advertise('/delta/suction', StringMsg)
pub_belt=node.advertise('/model/conveyor/link/belt/track_cmd_vel', Double)
pub_phase=node.advertise('/delta/phase', StringMsg)
_last_phase=[None]
def set_phase(status):
    # per-phase control logging in the plugin (issue #5)
    if status!=_last_phase[0]:
        _last_phase[0]=status; m=StringMsg(); m.data=status; pub_phase.publish(m)

cfg=ServerConfig(); cfg.set_sdf_file('worlds/pickplace.sdf')
server=Server(cfg)
DT=0.001; CHUNK=50  # 0.05 s sim per chunk
sim_t=0.0
def step(n=CHUNK):
    global sim_t
    server.run(True, n, False); sim_t += n*DT

CONTROL_REALISM = args.control_realism or os.environ.get('CONTROL_REALISM') == '1'
_actuator = ActuatorModel() if CONTROL_REALISM else None
_last_q_t = [None]
def send_q(p):
    q,_=ik(np.asarray(p,float))
    if _actuator is not None:
        dt = 0.0 if _last_q_t[0] is None else max(0.0, sim_t - _last_q_t[0])
        _last_q_t[0] = sim_t
        q = _actuator.step(q, dt)
    m=Vector3d(); m.x,m.y,m.z=q; pub_q.publish(m)
def suction(name):
    m=StringMsg(); m.data=name; pub_s.publish(m)
def belt(v):
    m=Double(); m.data=v; pub_belt.publish(m)

# video writer (frames grabbed from main camera sensor)
writer=None; last_frame_t=-1; hud=[]; frame_count=0
telemetry={'tau_max':None,'closure_mm':None,'at':-1.0}
def read_telemetry():
    # DeltaControl flushes results/control_log.csv every 10 ms sim;
    # tail the last complete line (throttled) for live HUD values.
    if sim_t-telemetry['at']<0.25: return
    telemetry['at']=sim_t
    try:
        with open('results/control_log.csv','rb') as fh:
            fh.seek(0,2); fh.seek(max(0,fh.tell()-512))
            lines=fh.read().decode(errors='ignore').strip().splitlines()
        parts=lines[-1].split(',')
        telemetry['tau_max']=max(abs(float(x)) for x in parts[4:7])
        telemetry['closure_mm']=float(parts[12])
    except Exception:
        pass  # HUD shows n/a until the plugin log exists
def record(status, counts):
    global writer,last_frame_t
    set_phase(status)
    if args.no_video or frames['main'] is None or sim_t-last_frame_t<1/30: return
    last_frame_t=sim_t
    f=frames['main'].copy()
    if frames['vision'] is not None:
        inset=cv2.resize(frames['vision'],(360,270))
        for d in update_vision():
            cv2.circle(inset,(int(d['u']*360/640),int(d['v']*270/480)),8,(0,255,255),2)
            cv2.putText(inset,d['color'],(int(d['u']*360/640)+10,int(d['v']*270/480)),
                        cv2.FONT_HERSHEY_SIMPLEX,.45,(0,255,255),1)
        f[10:280,910:1270]=inset
        cv2.rectangle(f,(910,10),(1270,280),(255,255,255),2)
        cv2.putText(f,'vision',(918,32),cv2.FONT_HERSHEY_SIMPLEX,.5,(255,255,255),1)
    if frames['closeup'] is not None:
        inset=cv2.resize(frames['closeup'],(320,240))
        f[418:658,950:1270]=inset
        cv2.rectangle(f,(950,418),(1270,658),(255,255,255),2)
        cv2.putText(f,'pick/place close-up',(958,440),cv2.FONT_HERSHEY_SIMPLEX,.5,(255,255,255),1)
    read_telemetry()
    tau=telemetry['tau_max']; clo=telemetry['closure_mm']
    tau_s=f"{tau:.2f}/1.40 N.m" if tau is not None else "n/a"
    clo_s=f"{clo:.2f} mm" if clo is not None else "n/a"
    cv2.rectangle(f,(0,640),(1280,720),(20,20,20),-1)
    cv2.putText(f,f"DELTA ROBOT - Gazebo dynamic  t={sim_t:5.1f}s  belt={args.belt*1000:.0f} mm/s  {status}",
                (16,670),cv2.FONT_HERSHEY_SIMPLEX,.62,(255,255,255),2)
    hud_counts = "  ".join(f"{c[0].upper()} {counts[c]}" for c in SC.colors)
    cv2.putText(f,f"sorted {hud_counts}  (verified = final poses, in run_result.json)",
                (16,700),cv2.FONT_HERSHEY_SIMPLEX,.55,(0,255,255),2)
    cv2.putText(f,f"torque max {tau_s}   closure err {clo_s}",
                (820,700),cv2.FONT_HERSHEY_SIMPLEX,.55,(255,255,255),2)
    if writer is None:
        os.makedirs(os.path.dirname(args.video),exist_ok=True)
        writer=cv2.VideoWriter(args.video,cv2.VideoWriter_fourcc(*'mp4v'),30,(1280,720))
    global frame_count
    while frame_count < sim_t*30:
        writer.write(f); frame_count+=1

HOME=np.array([0.,0.,0.34])
BOX={c:np.array([x,y,sc_mod.PLACE_Z])
     for c,(x,y) in SC.box_centers().items()}
# Drop slots: baseline proven offsets (scenario.SLOT_XY). The
# DropPlanner 2x2 grid (centres 51 mm apart, 4 mm wall clearance)
# was part of the seed 7+42 gate failure at f2056e0 (3/6 sorted,
# 1/6 verified), so placement stays on the baseline slots; longer
# streams stack layers there with capped carry/place heights
# (scenario.slot_points -- uncapped layer-3 carry z=0.48 is
# IK-unreachable and crashed Dash's 2026-12-25 re-gate).
def move(p0,p1,status,counts,vmax=0.45):
    # Jerk-limited S-curve shape (issue #5), time-scaled to the exact
    # baseline quintic duration. At f2056e0 the caps-solved duration
    # changed intercept/cycle timing and the seed 7+42 gate failed
    # (3/6 sorted, 1/6 verified vs baseline 6/6 in 33.6 s): long moves
    # ran faster with higher peak acceleration, short moves slower.
    # Scaling the profile to move_duration() restores baseline cycle
    # timing while keeping the bounded-jerk shape. SPEED_SCALE (#6)
    # scales the effective vmax; 1.0 = validated timing exactly.
    vmax=vmax*SC.speed_scale
    seg=PathSegment(p0,p1,vmax=vmax,amax=4.0*vmax,jmax=40.0*vmax)
    T=move_duration(seg.length,vmax); t0=sim_t
    while sim_t-t0<T:
        frac=min((sim_t-t0)/T,1.0)
        pos,_vel,_acc=seg.at(frac*seg.duration)
        send_q(np.asarray(pos,float)); step(); record(status,counts)
    send_q(np.asarray(p1,float)); return np.asarray(p1,float)
def dwell(T,status,counts,p=None,drift=0.0):
    t0=sim_t; p=np.asarray(p,float) if p is not None else None
    while sim_t-t0<T:
        if p is not None:
            q=p.copy(); q[0]+=drift*(sim_t-t0); send_q(q)
        step(); record(status,counts)
    return p+np.array([drift*T,0,0]) if p is not None else None

counts={c:0 for c in SC.colors}
events=[]; picked=set()
# warm up, start belt
send_q(HOME); belt(args.belt)
for _ in range(20): step(); belt(args.belt); record('starting',counts)
pos=HOME.copy(); cube_idx=0
colors=SC.colors
# cube model names follow spawn order in gen_world (scoring/suction addressing)
name_of=lambda i: f"cube_{i}_{colors[i%len(colors)]}"
def write_result(error=None):
    # Always leave results/run_result.json, even on a mid-run
    # failure: Dash's 2026-12-25 re-gate crash (uncaught IK
    # ValueError -> interpreter exit -> gz Server destructor
    # SIGABRT) produced no result file at all.
    final={}
    for i in range(args.cubes):
        nm=name_of(i); c=colors[i%len(colors)]
        if nm in poses:
            x,y,z=poses[nm]; bx,by,_=BOX[c]
            final[nm]=dict(pos=[x,y,z],in_correct_box=bool(abs(x-bx)<0.047 and abs(y-by)<0.047 and 0.21<z<SC.verified_z_max()))
    res=dict(counts=counts,sorted=sum(counts.values()),cubes=args.cubes,belt=args.belt,
             seed=args.seed,sim_time=sim_t,events=events,final=final,
             vision=metrics.summary(tracker), vision_realism=VISION_REALISM,
             control_realism=CONTROL_REALISM,
             n_colors=SC.n_colors,cube_mass_kg=SC.mass_kg,
             cube_size_m=SC.size_m,speed_scale=SC.speed_scale,
             verified=sum(1 for v in final.values() if v['in_correct_box']),
             error=error)
    os.makedirs('results',exist_ok=True)
    with open('results/run_result.json','w') as fh:
        json.dump(res,fh,indent=1)
    print(json.dumps(res,indent=1),flush=True)
    return res
run_error=None
try:
    while sum(counts.values())<args.cubes and sim_t<args.max_sim:
        # wait for next cube (in spawn order) to enter pick window, vision only
        target=None; vel_est=args.belt
        while sim_t<args.max_sim:
            step(); belt(args.belt); record('tracking',counts)
            if frames['vision'] is None: continue
            dets=update_vision()
            # Confirmed track predicted into the window (fresh within
            # 0.6 s, not missed==0), else raw-detection fallback at
            # base-detector strictness. See vision.select_target.
            target=select_target(tracker, dets, colors[cube_idx%len(colors)], sim_t)
            if target is not None:
                if target['vx'] is not None:
                    vel_est=target['vx']
                break
        if target is None: break
        color=target['color']
        # intercept: descend takes ~0.55 s; aim ahead of cube
        # Clamp intercept to the IK-reachable descend range
        # (x<=0.20 at descend height); a late selection near the
        # window end at high belt speed must miss, not crash.
        ix=min(target['x']+vel_est*1.35,0.20); iy=target['y']
        events.append(dict(cube=cube_idx,color=color,detect_x=target['x'],y=iy,vel=vel_est,t=sim_t,track_id=target.get('track_id'),source=target.get('source')))
        print(f"[{sim_t:.1f}] pick {color} #{cube_idx} at x={target['x']:.3f} y={iy:.3f} v={vel_est:.3f}",flush=True)
        pos=move(pos,[ix-vel_est*0.55,iy,0.34],f'to {color}',counts)
        # descend height scales with cube edge; 0.262 at the 40 mm default
        pos=move(pos,[ix,iy,round(0.222+SC.size_m,6)],f'descend {color}',counts,vmax=0.25)
        suction(name_of(cube_idx))
        pos=dwell(0.15,f'grip {color}',counts,p=pos,drift=vel_est)
        pos=move(pos,[pos[0],pos[1],0.36],f'lift {color}',counts,vmax=0.35)
        carry_pt,place_pt=SC.slot_points(color,counts[color])
        # Stacked places (layer >= 1) run slower: Dash re-gate
        # 2026-12-25 showed saturation 10.41% / closure 2.84 mm at
        # stacking heights vs ~1.4% / 0.35 mm on the seed gates.
        # Counts 0/1 keep validated speeds exactly.
        stacked=counts[color]>=len(sc_mod.SLOT_XY)
        pos=move(pos,carry_pt,f'carry {color}',counts,
                 vmax=0.30 if stacked else 0.40)
        pos=move(pos,place_pt,f'place {color}',counts,
                 vmax=0.12 if stacked else 0.18)
        suction('')
        dwell(0.35,f'release {color}',counts,p=pos)
        counts[color]+=1; cube_idx+=1
        pos=move(pos,HOME,'home',counts,vmax=0.45)
except Exception as exc:  # write partial result, exit nonzero, no abort
    run_error=f"{type(exc).__name__}: {exc}"
    print(f"RUN ERROR at t={sim_t:.3f}: {run_error}",flush=True)
if run_error is None:
    dwell(1.0,'done',counts,p=pos)
if writer: writer.release()
write_result(run_error)
sys.stdout.flush(); os._exit(1 if run_error else 0)  # gz Server destructor aborts on this VM
