"""Run the delta world in-process (gz-sim Python bindings).

Needed where gz-transport multicast discovery is unavailable (containers
without UDP multicast): server, joint-command publishers and the camera
subscriber all live in one process, where transport delivery works.
Saves camera frames as PNGs and logs joint states for verification.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from drive import Publisher, target, DURATION
from delta_kinematics import inverse_kinematics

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
def on_joint_state(msg):
    pos = {j.name: round(j.axis1.position, 4) for j in msg.joint}
    joint_log.append(pos)

node = Node()
node.subscribe(Image, "/delta/camera", on_image)
node.subscribe(ModelMsg, "/world/delta_world/model/DeltaFixed/joint_state", on_joint_state)
sim_time = [0.0]
def on_clock(msg):
    sim_time[0] = msg.sim.sec + msg.sim.nsec * 1e-9
node.subscribe(Clock, "/world/delta_world/clock", on_clock)

config = ServerConfig()
config.set_sdf_file(os.path.join(ROOT, "worlds/delta_world.sdf"))
server = Server(config)
server.run(False, 0, False)  # non-blocking, run until process exits
print("server started, waiting for sensors...", flush=True)
time.sleep(6)
print(f"frames so far: {frame_count[0]}", flush=True)

pub = Publisher()
start_sim = sim_time[0]
print(f"drive start at sim t={start_sim:.2f}", flush=True)
while True:
    t = sim_time[0] - start_sim
    if t > DURATION:
        break
    pub.publish(inverse_kinematics(target(t)))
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
os._exit(0)
