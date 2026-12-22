"""Delta geometry measured from Taha's original STL meshes / CAD assembly.

The STL vertices are in CAD assembly coordinates (mm). Measured anchors:
  motor centres   radius 66 mm from centre axis, z = 613 mm (CAD)
  upper-arm tips  radius ~203 mm, z = 593 mm (two arms; the third is
                  raised in CAD, z = 640 mm) -> upper-arm length 139 mm,
                  home pitch 8.3 deg below horizontal
  effector balls  6 balls, pair midpoints radius 35 mm, z = 326 mm,
                  pair spacing 56 mm
  forearm rod     tip anchor -> effector anchor = 316 mm
                  (mesh extent 330 mm including ball ends)
Arm azimuths in CAD: 150, 30, -90 degrees.
"""
import math

R_BASE = 0.066
R_EFF = 0.035
L_UPPER = 0.139
L_FORE = 0.316
Z_BASE = 0.620          # motor plane height in world (m)
ROD_OFFSET = 0.028      # tangential half-spacing of each rod pair (m)
PHIS = [math.radians(a) for a in (150, 30, -90)]
THETA_HOME = math.radians(8.3)   # upper-arm pitch below horizontal at home
EFF_HOME_Z = Z_BASE - 0.287      # effector centre height at home


def elbow(theta, phi):
    r = R_BASE + L_UPPER * math.cos(theta)
    return (r * math.cos(phi), r * math.sin(phi), Z_BASE - L_UPPER * math.sin(theta))


def inverse_kinematics(p):
    """[theta1..3] rad below horizontal for effector centre p (world)."""
    thetas = []
    for phi in PHIS:
        u = (math.cos(phi), math.sin(phi))
        ex, ey = p[0] + R_EFF * u[0], p[1] + R_EFF * u[1]
        er = ex * u[0] + ey * u[1] - R_BASE
        et = -ex * u[1] + ey * u[0]
        ez = p[2] - Z_BASE
        l_fore = math.sqrt(max(L_FORE**2 - et**2, 1e-9))
        k = (L_UPPER**2 + er**2 + ez**2 - l_fore**2) / (2 * L_UPPER)
        r = math.hypot(er, ez)
        if abs(k) > r:
            raise ValueError(f"target {p} unreachable for arm phi={phi}")
        a = math.atan2(ez, er)
        cands = [x for x in (-a + math.acos(k / r), -a - math.acos(k / r))
                 if -0.3 <= x <= 1.5]
        thetas.append(cands[0] if cands else -a + math.acos(k / r))
    return thetas


if __name__ == "__main__":
    home = (0.0, 0.0, EFF_HOME_Z)
    print("home thetas (deg):", [round(math.degrees(t), 2)
                                  for t in inverse_kinematics(home)])
    for p in [(0.04, 0, EFF_HOME_Z), (0, 0.04, EFF_HOME_Z + 0.015),
              (-0.04, -0.02, EFF_HOME_Z - 0.015)]:
        print(p, [round(math.degrees(t), 1) for t in inverse_kinematics(p)])
