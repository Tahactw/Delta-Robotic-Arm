"""Drive the three motor joints through a smooth delta trajectory.

Joint position = upper-arm pitch below horizontal (home = 8.83 deg,
as in CAD), so commands are the IK thetas directly. Firmware
(deltaxrobot/Delta-X-Firmware, DELTA_X_PULY_S) uses the same sign:
elbow z = -RD_RF*sin(theta), so positive theta pitches the arm
down; its -38.5 deg home is the raised endstop position, not the
operating pose. Firmware geometry RD_RF=130, RD_RE=315 mm and
pivot/effector radii 259.04/(2*sqrt3)=74.8, 120/(2*sqrt3)=34.6 mm
match the STEP-measured anchors in delta_kinematics.py.

Trajectory: hold home -> two circular loops (r=40 mm) with vertical
bob -> return home. Peak speed 63 mm/s and peak accel ~100 mm/s^2,
well inside firmware defaults (300 mm/s, 2000 mm/s^2); the radius
envelope is smoothstep (C1) so entry/exit have no velocity corners
exciting the closed loop.
"""
import math, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from delta_kinematics import inverse_kinematics, EFF_HOME_Z

HOME = (0.0, 0.0, EFF_HOME_Z)
THETA0 = inverse_kinematics(HOME)[0]
DURATION = 12.0
RATE = 30.0

def _smoothstep(x):
    x = min(1.0, max(0.0, x))
    return x * x * (3.0 - 2.0 * x)

def target(t):
    if t < 1.0:
        return HOME
    if t < 9.0:
        u = (t - 1.0) / 8.0
        amp = _smoothstep((t - 1.0) / 1.5) * _smoothstep((9.0 - t) / 1.5)
        ang = 2 * math.pi * 2 * u
        return (amp * 0.040 * math.cos(ang),
                amp * 0.040 * math.sin(ang),
                HOME[2] + amp * 0.015 * math.sin(2 * ang))
    return HOME

def joint_commands(t):
    return inverse_kinematics(target(t))

class Publisher:
    def __init__(self):
        self.topics = [f"/delta/motor_{i}/cmd_pos" for i in (1, 2, 3)]
        self.node = None
        try:
            from gz.transport13 import Node
            from gz.msgs10.double_pb2 import Double
            self.node = Node(); self.Double = Double
            self.pubs = [self.node.advertise(t, Double) for t in self.topics]
            print("using gz-transport python bindings", flush=True)
        except Exception as e:
            print(f"gz-transport bindings unavailable ({e}); using gz topic CLI", flush=True)

    def publish(self, cmds):
        if self.node:
            for pub, c in zip(self.pubs, cmds):
                msg = self.Double(); msg.data = c; pub.publish(msg)
        else:
            for topic, c in zip(self.topics, cmds):
                subprocess.Popen(["gz", "topic", "-t", topic, "-m", "gz.msgs.Double",
                                  "-p", f"data: {c:.6f}"],
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

if __name__ == "__main__":
    pub = Publisher()
    start = time.time()
    while True:
        t = time.time() - start
        if t > DURATION:
            break
        pub.publish(joint_commands(t))
        time.sleep(max(0.0, start + (int(t * RATE) + 1) / RATE - time.time()))
    print("drive done", flush=True)
