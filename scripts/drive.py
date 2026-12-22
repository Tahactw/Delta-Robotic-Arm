"""Drive the three motor joints through a smooth delta trajectory.

Publishes JointPositionController targets computed by inverse kinematics:
hold -> ramp to home -> two circular loops with vertical bob -> home.
Uses gz-transport Python bindings when available, else `gz topic` CLI.
"""
import math, os, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from delta_kinematics import inverse_kinematics, Z_BASE

HOME = (0.0, 0.0, Z_BASE - 0.315)
DURATION = 14.0
RATE = 30.0

def smooth(a, b, t):
    t = max(0.0, min(1.0, t))
    s = t * t * (3 - 2 * t)
    return tuple(a[i] + (b[i] - a[i]) * s for i in range(3))

def target(t):
    if t < 1.0:
        return (0.0, 0.0, Z_BASE - 0.2679)  # assembled pose, theta = 0
    if t < 3.0:
        return smooth((0.0, 0.0, Z_BASE - 0.2679), HOME, (t - 1.0) / 2.0)
    if t < 11.0:
        u = (t - 3.0) / 8.0
        amp = min(1.0, (t - 3.0) / 1.0, (11.0 - t) / 1.0)
        ang = 2 * math.pi * 2 * u
        return (HOME[0] + amp * 0.045 * math.cos(ang),
                HOME[1] + amp * 0.045 * math.sin(ang),
                HOME[2] + amp * 0.018 * math.sin(2 * ang))
    if t < 13.0:
        return HOME
    return HOME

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

    def publish(self, thetas):
        if self.node:
            for pub, th in zip(self.pubs, thetas):
                msg = self.Double(); msg.data = th; pub.publish(msg)
        else:
            for topic, th in zip(self.topics, thetas):
                subprocess.Popen(["gz", "topic", "-t", topic, "-m", "gz.msgs.Double",
                                  "-p", f"data: {th:.6f}"],
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

if __name__ == "__main__":
    pub = Publisher()
    start = time.time()
    while True:
        t = time.time() - start
        if t > DURATION:
            break
        thetas = inverse_kinematics(target(t))
        pub.publish(thetas)
        if int(t * RATE) % 30 == 0:
            print(f"t={t:5.2f} thetas(deg)={[round(math.degrees(x),1) for x in thetas]}", flush=True)
        time.sleep(max(0.0, start + (int(t * RATE) + 1) / RATE - time.time()))
    print("drive done", flush=True)
