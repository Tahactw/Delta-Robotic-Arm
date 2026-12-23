#!/usr/bin/env python3
"""Delta Robot pick-and-place: Gazebo physics + overhead OpenCV vision +
intercept control. Robot links kinematic (exact IK), cubes/belt/boxes/
suction-force full Bullet physics. See README for honest split.

Vision pipeline follows deltaxrobot/Delta-X-Software patterns (Apache-2.0):
HSV colour blobs (hue wrap for red), 2-hit track confirmation,
capture-stamped detections, intercept = pos + v*(age + time-to-contact),
follow-belt dwell during grip, M03/M05-style suction with dwell.
"""
import json, math, os, sys, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
os.environ.setdefault("GZ_SIM_RESOURCE_PATH", os.path.join(ROOT, "models"))
os.environ.setdefault("SDF_PATH", os.path.join(ROOT, "models"))

from gz.sim8 import Server, ServerConfig
from gz.transport13 import Node
from gz.msgs10.image_pb2 import Image
from gz.msgs10.clock_pb2 import Clock
from gz.msgs10.pose_v_pb2 import Pose_V
from gz.msgs10.stringmsg_pb2 import StringMsg
from gz.msgs10.double_pb2 import Double
from gz.msgs10.empty_pb2 import Empty
from PIL import Image as PILImage
import cv2
import robot, vision

BELT_SPEED = float(os.environ.get("BELT_SPEED", "0.05"))
BOX_X = {"red": -0.115, "green": 0.0, "blue": 0.115}
BOX_Y = 0.145          # drop point (box centre y=0.175)
HOME = np.array([0.0, 0.0, 0.125])
HOVER_Z, PICK_Z, CARRY_Z = 0.110, 0.080, 0.150
FRAMES = os.path.join(ROOT, "frames")
os.makedirs(FRAMES, exist_ok=True)
for sub in ("main", "vision"):
    os.makedirs(os.path.join(FRAMES, sub), exist_ok=True)
    for f in os.listdir(os.path.join(FRAMES, sub)):
        os.remove(os.path.join(FRAMES, sub, f))

sim = {"t": 0.0}
main_frames = []       # (t, path)
vision_log = []        # {t, dets:[...]} for overlay + scoring
gt = {}                # name -> (x,y,z) ground truth, scoring only
pose_log = []          # [t, name, x,y,z, qx,qy,qz,qw] cubes, wobble scoring
cmd_log = []           # [t, px,py,pz] commanded effector centre
suction_log = []       # [t, on, color]
_last_pose_log = [-1.0]
tracker = vision.Tracker()
events = []            # (t, status text)
counters = {"red": 0, "green": 0, "blue": 0}
status = {"text": "Initialising", "target": None}

def log_event(text):
    events.append((round(sim["t"], 2), text))
    status["text"] = text
    print(f"[{sim['t']:6.2f}] {text}", flush=True)

node = Node()
pose_pub = node.advertise("/delta/link_poses", Pose_V)
suction_pub = node.advertise("/delta/suction", StringMsg)
belt_pub = node.advertise("/model/belt/link/belt_link/track_cmd_vel", Double)
detach_pubs = [node.advertise(f"/suction/cube_{i}/detach", Empty)
               for i in range(6)]

def publish_robot(p):
    msg = Pose_V()
    for name, (pos, quat) in robot.link_poses(p).items():
        pose = msg.pose.add()
        pose.name = name
        pose.position.x, pose.position.y, pose.position.z = map(float, pos)
        (pose.orientation.x, pose.orientation.y,
         pose.orientation.z, pose.orientation.w) = map(float, quat)
    pose_pub.publish(msg)

def suction(on, color=""):
    m = StringMsg(); m.data = ("on:" + color) if on else "off"
    suction_pub.publish(m)
    suction_log.append([round(sim["t"], 3), bool(on), color])

def on_clock(m):
    sim["t"] = m.sim.sec + m.sim.nsec * 1e-9

def on_main_image(msg):
    img = PILImage.frombytes("RGB", (msg.width, msg.height), msg.data)
    path = os.path.join(FRAMES, "main", f"f{len(main_frames):05d}.png")
    img.save(path)
    main_frames.append((sim["t"], path))

def on_vision_image(msg):
    frame = np.frombuffer(msg.data, np.uint8).reshape(msg.height, msg.width, 3)
    bgr = cv2.cvtColor(frame, cv2.COLOR_RGB2BGR)
    dets = vision.detect(bgr)
    tracker.update(dets, sim["t"])
    path = os.path.join(FRAMES, "vision", f"f{len(vision_log):05d}.png")
    PILImage.fromarray(frame).save(path)
    vision_log.append({"t": sim["t"], "path": path,
                       "dets": [{k: d[k] for k in ("color", "u", "v", "x", "y")}
                                for d in dets]})

def on_pose(msg):
    for p in msg.pose:
        gt[p.name] = (p.position.x, p.position.y, p.position.z)
    if sim["t"] - _last_pose_log[0] >= 0.008:
        _last_pose_log[0] = sim["t"]
        for p in msg.pose:
            if p.name.startswith("cube_"):
                pose_log.append([round(sim["t"], 3), p.name,
                                 p.position.x, p.position.y, p.position.z,
                                 p.orientation.x, p.orientation.y,
                                 p.orientation.z, p.orientation.w])

node.subscribe(Clock, "/world/pickplace/clock", on_clock)
node.subscribe(Image, "/delta/main_camera", on_main_image)
node.subscribe(Image, "/delta/vision_camera", on_vision_image)
node.subscribe(Pose_V, "/world/pickplace/pose/info", on_pose)

# ---------------- controller state machine ----------------
class Controller:
    def __init__(self):
        self.state = "wait"
        self.traj = robot.Trajectory([(0.0, HOME)])
        self.target = None        # track dict
        self.done_ids = set()
        self.phase_t = 0.0
        self.pick_xy = None
        self.results = []

    def move(self, t, points):
        """points: [(dt, xyz)] relative to t, from current position."""
        cur = self.traj.at(t)
        self.traj = robot.Trajectory([(t, cur)] +
                                     [(t + dt, p) for dt, p in points])

    def step(self, t):
        p = self.traj.at(t)
        if self.state == "wait":
            # claim downstream-most confirmed track not done, in window
            cands = [tr for tr in tracker.tracks
                     if tr["hits"] >= 2 and tr["id"] not in self.done_ids
                     and -0.55 < tracker.predict(tr, t)[0] < -0.10
                     and abs(tracker.predict(tr, t)[1]) < 0.05]
            if cands:
                self.target = max(cands, key=lambda tr: tracker.predict(tr, t)[0])
                self.state = "intercept"
                log_event(f"Detected {self.target['color']} cube "
                          f"at x={tracker.predict(self.target,t)[0]*1000:.0f}mm "
                          f"y={tracker.predict(self.target,t)[1]*1000:.0f}mm")
        elif self.state == "intercept":
            tr = self.target
            cx, cy = tracker.predict(tr, t)
            # time for cube to reach pick x=0; hover above predicted path
            t_hit = max((0.0 - cx) / max(tr["vx"], 0.01), 0.0)
            hover = np.array([max(min(cx + tr["vx"] * 0.9, 0.0), -0.085), cy, HOVER_Z])
            self.traj = robot.Trajectory([(t, p), (t + 0.45, hover)])
            if cx > -0.085:
                # descend while following belt (sync dwell)
                x0 = cx
                pts = []
                for dt, z in [(0.25, 0.096), (0.45, PICK_Z)]:
                    pts.append((dt, [x0 + tr["vx"] * dt, cy, z]))
                self.move(t, pts)
                self.state, self.phase_t = "descend", t + 0.45
                log_event(f"Intercepting {tr['color']} cube")
        elif self.state == "descend" and t >= self.phase_t:
            suction(True, self.target["color"])
            self.state, self.phase_t = "grip", t + 0.22
            log_event("Suction ON")
        elif self.state == "grip":
            # follow belt during grip dwell, then lift
            tr = self.target
            cx, cy = tracker.predict(tr, t)
            if t < self.phase_t:
                self.traj = robot.Trajectory(
                    [(t, p), (t + 0.1, [cx, cy, PICK_Z])])
            else:
                self.move(t, [(0.40, [p[0] + 0.01, p[1], CARRY_Z])])
                self.state, self.phase_t = "lift", t + 0.40
        elif self.state == "lift" and t >= self.phase_t:
            color = self.target["color"]
            box = np.array([BOX_X[color], BOX_Y, CARRY_Z])
            dist = np.linalg.norm(box - p)
            dur = max(dist / 0.30, 0.55)
            self.move(t, [(dur, box)])
            self.state, self.phase_t = "carry", t + dur
            log_event(f"Carrying {color} cube to {color} box")
        elif self.state == "carry" and t >= self.phase_t:
            color = self.target["color"]
            self.move(t, [(0.25, [BOX_X[color], BOX_Y, 0.110])])
            self.state, self.phase_t = "place", t + 0.25
        elif self.state == "place" and t >= self.phase_t:
            suction(False)
            color = self.target["color"]
            counters[color] += 1
            self.done_ids.add(self.target["id"])
            self.results.append({"color": color, "t": round(t, 2)})
            log_event(f"Released {color} cube in {color} box "
                      f"({sum(counters.values())}/6)")
            self.move(t, [(0.3, [p[0], p[1], CARRY_Z]),
                          (0.65, HOME)])
            self.state, self.phase_t = "return", t + 0.65
            self.target = None
        elif self.state == "return" and t >= self.phase_t:
            self.state = "wait"
        return self.traj.at(t)

def main():
    config = ServerConfig()
    config.set_sdf_file(os.path.join(ROOT, "worlds", "pickplace.sdf"))
    server = Server(config)
    server.run(False, 0, False)
    print("server started", flush=True)
    ctrl = Controller()
    publish_robot(HOME)
    last_pub = 0.0
    deadline = time.time() + 1200  # 720p + fine meshes render ~2fps software
    while time.time() < deadline:
        t = sim["t"]
        if int(t*2) != getattr(ctrl, "_belt", -1):
            ctrl._belt = int(t*2)
            m = Double(); m.data = BELT_SPEED; belt_pub.publish(m)
            if t < 2.0:
                for dp in detach_pubs:
                    dp.publish(Empty())
        if t > 1.0:
            p = ctrl.step(t)
            if t - last_pub >= 1 / 60:
                publish_robot(p)
                cmd_log.append([round(t, 3)] + [float(v) for v in p])
                last_pub = t
        if sum(counters.values()) >= 6 and ctrl.state == "wait" and t > 5:
            # settle 1.5 s to show final boxes
            if not hasattr(ctrl, "settle_t"):
                ctrl.settle_t = t + 1.5
                log_event("All cubes sorted")
            elif t >= ctrl.settle_t:
                break
        if int(t*2) != getattr(ctrl, "_dbg", -1):
            ctrl._dbg = int(t*2)
            print("DBG", round(t,1), ctrl.state,
                  [(tr["color"], round(tracker.predict(tr,t)[0],3),
                    round(tracker.predict(tr,t)[1],3), round(tr["vx"],3), tr["hits"])
                   for tr in tracker.tracks], flush=True)
        if t > float(os.environ.get("PP_MAX_T","75")):
            log_event("Timeout")
            break
        time.sleep(0.002)
    time.sleep(0.5)
    summary = {
        "counters": counters, "events": events, "results": ctrl.results,
        "sim_time": round(sim["t"], 2),
        "main_frames": main_frames,
        "vision_log": vision_log,
        "ground_truth_final": {k: [round(v, 4) for v in val]
                               for k, val in gt.items() if k.startswith("cube") or k=="belt"},
    }
    with open(os.path.join(ROOT, "wobble_log.json"), "w") as fh:
        json.dump({"pose_log": pose_log, "cmd_log": cmd_log,
                   "suction_log": suction_log}, fh)
    with open(os.path.join(ROOT, "run_summary.json"), "w") as fh:
        json.dump(summary, fh)
    print("SUMMARY", json.dumps({k: summary[k] for k in
          ("counters", "sim_time", "ground_truth_final")}), flush=True)
    os._exit(0)

if __name__ == "__main__":
    main()
