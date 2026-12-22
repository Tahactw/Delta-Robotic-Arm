"""Delta geometry derived from Taha's original STL meshes (mm, scale 0.001).

Measured with a stdlib binary-STL parser (bounds + PCA extents):
  Upperarm*.stl   PCA extent ~150 mm, width ~66 mm, thickness ~24 mm
  Forearm.stl     PCA extent ~330 mm, rod cross-section ~14x14 mm
  EndEffector.stl 98 x 88 x 20 mm plate
  Shaft.stl       22 mm long, ~8 mm diameter
  DummyLink.stl   ~10 mm ball
Joint-centre lengths are slightly shorter than mesh extents (hubs/balls
extend past the pivots), hence the values below. These are engineering
estimates from the meshes, not CAD-exact dimensions.
"""
import math

R_BASE = 0.080    # motor anchor radius (m)
R_EFF = 0.045     # end-effector anchor radius (m)
L_UPPER = 0.140   # upper-arm joint-centre length (m)
L_FORE = 0.320    # forearm rod joint-centre length (m)
Z_BASE = 0.650    # base height in world (m)
ROD_OFFSET = 0.025  # tangential half-spacing of each rod pair (m)
PHIS = [math.radians(a) for a in (90, 210, 330)]


def elbow(theta, phi):
    """Elbow (upper-arm tip) position; theta = angle below horizontal."""
    r = R_BASE + L_UPPER * math.cos(theta)
    return (r * math.cos(phi), r * math.sin(phi), Z_BASE - L_UPPER * math.sin(theta))


def effector_home_z(theta=0.0):
    er = (R_BASE + L_UPPER * math.cos(theta)) - R_EFF
    return Z_BASE - L_UPPER * math.sin(theta) - math.sqrt(max(L_FORE**2 - er**2, 0.0))


def inverse_kinematics(p):
    """Return [theta1, theta2, theta3] (rad below horizontal) for effector centre p."""
    thetas = []
    for phi in PHIS:
        u = (math.cos(phi), math.sin(phi))
        # effector anchor relative to motor anchor, in (radial, vertical) plane
        ex, ey = p[0] + R_EFF * u[0], p[1] + R_EFF * u[1]
        er = ex * u[0] + ey * u[1] - R_BASE
        et = -ex * u[1] + ey * u[0]  # tangential offset shortens in-plane rod reach
        ez = p[2] - Z_BASE
        l_fore = math.sqrt(max(L_FORE**2 - et**2, 1e-9))
        # |L1*(cos t, -sin t) - (er, ez)| = L2  ->  er*cos t - ez*sin t = k
        k = (L_UPPER**2 + er**2 + ez**2 - l_fore**2) / (2 * L_UPPER)
        r = math.hypot(er, ez)
        if abs(k) > r:
            raise ValueError(f"target {p} unreachable for arm at phi={phi}")
        # er*cos t - ez*sin t = r*cos(t + a), a = atan2(ez, er)
        a = math.atan2(ez, er)
        t = -a + math.acos(k / r)
        # pick the branch with elbow out/down (theta in [-0.2, 1.4])
        t2 = -a - math.acos(k / r)
        cands = [x for x in (t, t2) if -0.3 <= x <= 1.5]
        thetas.append(cands[0] if cands else t)
    return thetas


if __name__ == "__main__":
    home = (0.0, 0.0, Z_BASE - 0.340)
    print("home thetas (deg):", [round(math.degrees(t), 2) for t in inverse_kinematics(home)])
    print("theta=0 effector z:", round(effector_home_z(0.0), 4))
    for p in [(0.06, 0, Z_BASE - 0.34), (0, 0.06, Z_BASE - 0.31), (-0.06, -0.04, Z_BASE - 0.37)]:
        print(p, [round(math.degrees(t), 1) for t in inverse_kinematics(p)])
