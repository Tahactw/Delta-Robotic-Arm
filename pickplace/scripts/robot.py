"""Delta kinematics (STEP-measured, firmware-verified) + link pose solver."""
import math
import numpy as np
from scipy.spatial.transform import Rotation as Rot

R_BASE, R_EFF = 0.075, 0.0348
L_UPPER, L_FORE = 0.1299, 0.3164
Z_BASE, ROD_OFFSET = 0.358, 0.0286
PHIS = [math.radians(a) for a in (-60, 60, 180)]
ROT = math.radians(30)          # robot rotated 30 deg in world (STEP azimuths)
HOME = np.array([0.0, 0.0, 0.105])

def inverse_kinematics(p):
    thetas = []
    for phi in PHIS:
        u = np.array([math.cos(phi), math.sin(phi)])
        e = np.array(p[:2]) + R_EFF * u
        er = e @ u - R_BASE
        et = -e[0] * u[1] + e[1] * u[0]
        ez = p[2] - Z_BASE
        lf = math.sqrt(max(L_FORE**2 - et**2, 1e-9))
        k = (L_UPPER**2 + er**2 + ez**2 - lf**2) / (2 * L_UPPER)
        R = math.hypot(er, ez)
        if abs(k) > R:
            raise ValueError(f"unreachable {p}")
        base = math.atan2(-ez, er)
        cands = [((base + s * math.acos(k / R) + math.pi) % (2 * math.pi)) - math.pi
                 for s in (1, -1)]
        thetas.append(min(cands, key=lambda c: abs(c - 0.35)))
    return thetas

def link_poses(p):
    """World poses {name: (pos, quat_xyzw)} for effector centre p."""
    p = np.asarray(p, float)
    c, s = math.cos(-ROT), math.sin(-ROT)
    thetas = inverse_kinematics((c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]))
    poses = {}
    for i, phi0 in enumerate(PHIS, 1):
        phi = phi0 + ROT
        u = np.array([math.cos(phi), math.sin(phi), 0.0])
        tang = np.array([-math.sin(phi), math.cos(phi), 0.0])
        th = thetas[i - 1]
        pivot = u * R_BASE + np.array([0, 0, Z_BASE])
        X = u * math.cos(th) + np.array([0, 0, -math.sin(th)])
        R = np.column_stack([X, tang, np.cross(X, tang)])
        poses[f"upperarm_{i}"] = (pivot, Rot.from_matrix(R).as_quat())
        tip = pivot + X * L_UPPER
        for j, sgn in enumerate((-1, 1), 1):
            top = tip + tang * sgn * ROD_OFFSET
            bot = p + u * R_EFF + tang * sgn * ROD_OFFSET
            d = bot - top; d /= np.linalg.norm(d)
            y = tang - (tang @ d) * d; y /= np.linalg.norm(y)
            R = np.column_stack([d, y, np.cross(d, y)])
            poses[f"forearm_{i}_{j}"] = (top, Rot.from_matrix(R).as_quat())
    poses["end_effector"] = (p, np.array([0, 0, 0, 1.0]))
    return poses

def smoothstep(a):
    a = min(1.0, max(0.0, a))
    return a * a * (3 - 2 * a)

class Trajectory:
    """Piecewise smoothstep segments through waypoints [(t, xyz), ...]."""
    def __init__(self, waypoints):
        self.wp = sorted(waypoints)
    def at(self, t):
        if t <= self.wp[0][0]:
            return np.array(self.wp[0][1], float)
        for (t0, p0), (t1, p1) in zip(self.wp, self.wp[1:]):
            if t <= t1:
                a = smoothstep((t - t0) / max(t1 - t0, 1e-6))
                return np.array(p0) + a * (np.array(p1) - np.array(p0))
        return np.array(self.wp[-1][1], float)
    @property
    def end(self):
        return self.wp[-1][0]
