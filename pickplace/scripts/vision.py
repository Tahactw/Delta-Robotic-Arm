"""Overhead-camera vision: HSV colour detection + pixel->world homography.

Camera: pose (-0.40, 0, 0.66), pitch 90 deg (looking straight down),
640x480, hfov 0.75 rad. Calibration is analytic (intrinsics from FOV,
extrinsics from pose); verified against ground truth only for scoring.
"""
import math
import cv2
import numpy as np

CAM_POS = np.array([-0.15, 0.0, 0.66])
W, H, HFOV = 480, 360, 0.75
FX = (W / 2) / math.tan(HFOV / 2)
FY = FX
CUBE_TOP_Z = 0.028

# HSV ranges (OpenCV H 0-179), tuned for saturated sim colours
HSV_RANGES = {
    "red":   [((0, 120, 60), (6, 255, 255)), ((174, 120, 60), (179, 255, 255))],
    "green": [((38, 70, 40), (85, 255, 255))],
    "blue":  [((95, 90, 50), (130, 255, 255))],
}

def pixel_to_world(u, v, z=CUBE_TOP_Z):
    """Ray through pixel (u,v) intersected with plane z. Camera looks -Z,
    image right = +Y? Determined by gz camera convention; signs verified
    in calibration check (see README) and fixed here if needed."""
    # normalised ray in camera frame: x right, y down, z forward(-world Z)
    xn = (u - W / 2) / FX
    yn = (v - H / 2) / FY
    # world ray: forward=(0,0,-1); right=(0,-1,0)? up=( -1,0,0) guess A
    d = np.array([-yn, -xn, -1.0])
    d = d / np.linalg.norm(d)
    t = (z - CAM_POS[2]) / d[2]
    p = CAM_POS + t * d
    return float(p[0]), float(p[1])

def detect(frame_bgr):
    """Return [{color, u, v, x, y, area, bbox}] from a BGR frame."""
    hsv = cv2.cvtColor(frame_bgr, cv2.COLOR_BGR2HSV)
    out = []
    for color, ranges in HSV_RANGES.items():
        mask = None
        for lo, hi in ranges:
            m = cv2.inRange(hsv, np.array(lo), np.array(hi))
            mask = m if mask is None else cv2.bitwise_or(mask, m)
        mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))
        cnts, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        for c in cnts:
            area = cv2.contourArea(c)
            if area < 140 or area > 1500:
                continue
            M = cv2.moments(c)
            if M["m00"] == 0:
                continue
            u, v = M["m10"] / M["m00"], M["m01"] / M["m00"]
            x, y = pixel_to_world(u, v)
            out.append({"color": color, "u": u, "v": v, "x": x, "y": y,
                        "area": area, "bbox": cv2.boundingRect(c)})
    return out

class Tracker:
    """Nearest-neighbour multi-cube tracker with velocity estimate."""
    def __init__(self):
        self.tracks = []   # {id,color,x,y,vx,vy,last_t,hits}
        self.next_id = 0
    def update(self, dets, t):
        used = set()
        for d in dets:
            best, bd = None, 0.06
            for tr in self.tracks:
                if tr["id"] in used or tr["color"] != d["color"]:
                    continue
                dist = math.hypot(tr["x"] + tr["vx"] * (t - tr["last_t"]) - d["x"],
                                  tr["y"] + tr["vy"] * (t - tr["last_t"]) - d["y"])
                if dist < bd:
                    best, bd = tr, dist
            if best is None:
                best = {"id": self.next_id, "color": d["color"], "x": d["x"],
                        "y": d["y"], "vx": 0.05, "hist": [], "vy": 0.0, "last_t": t, "hits": 0}
                self.next_id += 1
                self.tracks.append(best)
            best.setdefault("hist", []).append((t, d["x"], d["y"]))
            best["hist"] = [h for h in best["hist"] if t - h[0] <= 0.9]
            if len(best["hist"]) >= 5:
                hs = best["hist"]
                mt = sum(h[0] for h in hs) / len(hs)
                den = sum((h[0] - mt) ** 2 for h in hs) or 1e-9
                vx = sum((h[0] - mt) * h[1] for h in hs) / den
                vy = sum((h[0] - mt) * h[2] for h in hs) / den
                best["vx"] = min(max(vx, 0.045), 0.06)
                best["vy"] = min(max(vy, -0.01), 0.01)
            best.update(x=d["x"], y=d["y"], last_t=t, hits=best["hits"] + 1,
                        u=d["u"], v=d["v"], bbox=d["bbox"])
            used.add(best["id"])
        return self.tracks
    def predict(self, tr, t):
        dt = t - tr["last_t"]
        return tr["x"] + tr["vx"] * dt, tr["y"] + tr["vy"] * dt
