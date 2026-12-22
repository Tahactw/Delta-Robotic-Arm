"""Run the delta world in-process (gz-sim Python bindings).

Needed where gz-transport multicast discovery is unavailable (containers
without UDP multicast): server, joint-command publishers and the camera
subscriber all live in one process, where transport delivery works.
Saves camera frames as PNGs and logs joint states for verification.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from drive import Publisher, joint_commands, DURATION

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FRAMES = os.environ.get("DELTA_FRAMES", "/tmp/delta_frames")
os.makedirs(FRAMES, exist_ok=True)
os.environ.setdefault("GZ_SIM_RESOURCE_PATH", os.path.join(ROOT, "models"))
os.environ.setdefault("SDF_PATH", os.path.join(ROOT, "models"))

from gz.sim8 import Server, ServerConfig
from gz.transport13 import Node
from gz.msgs10.image_pb2 import Image
from gz.msgs10.model_pb2 import Model as ModelMsg
from gz.msgs10.clock_pb2 import Clock
from PIL import Image as PILImage

frame_count = [0]
def on_image(msg):
    img = PILImage.frombytes("RGB", (msg.width, msg.height), msg.data)
    img.save(os.path.join(FRAMES, f"frame_{frame_count[0]:05d}.png"))
    frame_count[0] += 1

joint_log = []
joint_rows = []
def on_joint_state(msg):
    pos = {j.name: round(j.axis1.position, 4) for j in msg.joint}
    joint_log.append(pos)
    joint_rows.append((sim_time[0],
                       *[next((j.axis1.position for j in msg.joint
                                if j.name == f"motor_{i}"), float("nan"))
                         for i in (1, 2, 3)],
                       *[next((j.axis1.velocity for j in msg.joint
                                if j.name == f"motor_{i}"), float("nan"))
                         for i in (1, 2, 3)]))

node = Node()
node.subscribe(Image, "/delta/camera", on_image)
node.subscribe(ModelMsg, "/world/delta_world/model/DeltaFixed/joint_state", on_joint_state)
sim_time = [0.0]
def on_clock(msg):
    sim_time[0] = msg.sim.sec + msg.sim.nsec * 1e-9
node.subscribe(Clock, "/world/delta_world/clock", on_clock)

config = ServerConfig()
config.set_sdf_file(os.environ.get(
    "DELTA_WORLD", os.path.join(ROOT, "worlds/delta_world.sdf")))
server = Server(config)
server.run(False, 0, False)  # non-blocking, run until process exits
print("server started, waiting for sensors...", flush=True)
pub = Publisher()
# Hold home from the first step: with no command the position
# controllers default to 0 rad and fight gravity/the closed loop,
# which seeds the vibration Taha saw.
wait_deadline = time.time() + float(os.environ.get("DELTA_WAIT_SEC", "30"))
while frame_count[0] == 0 and time.time() < wait_deadline:
    pub.publish(joint_commands(0.0))
    time.sleep(0.02)
print(f"frames so far: {frame_count[0]}", flush=True)
start_sim = sim_time[0]
print(f"drive start at sim t={start_sim:.2f}", flush=True)
cmd_rows = []
while True:
    t = sim_time[0] - start_sim
    if t > DURATION:
        break
    cmds = joint_commands(t)
    cmd_rows.append((t, *cmds))
    pub.publish(cmds)
    time.sleep(0.02)
print(f"drive end at sim t={sim_time[0]:.2f}", flush=True)
time.sleep(2)
print(f"frames saved: {frame_count[0]}", flush=True)
if joint_log:
    print("joint state first:", joint_log[0], flush=True)
    print("joint state mid:", joint_log[len(joint_log) // 2], flush=True)
    print("joint state last:", joint_log[-1], flush=True)
else:
    print("WARNING: no joint states received", flush=True)
log_path = os.environ.get("DELTA_JOINT_LOG")
if log_path:
    with open(log_path, "w") as fh:
        fh.write(f"# drive_start_sim={start_sim}\n")
        fh.write("sim_t,m1,m2,m3,v1,v2,v3\n")
        for row in joint_rows:
            fh.write(",".join(f"{v:.6f}" for v in row) + "\n")
    with open(log_path + ".cmd", "w") as fh:
        fh.write("t,c1,c2,c3\n")
        for row in cmd_rows:
            fh.write(",".join(f"{v:.6f}" for v in row) + "\n")
    print(f"joint log: {log_path} ({len(joint_rows)} rows)", flush=True)
os._exit(0)
