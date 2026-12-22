"""Delta geometry measured from Taha's STEP assembly (Delta X 1.STEP).

STEP coords: Y-up, mm, delta axis at (x=154, z=138.5). Measured:
  motor/output-shaft pivot  radius 75 mm, height y=58 mm
    (Bearing 8_16 centres + GT2_60T pulley centre share x/y)
  upper-arm tip / rod top   radius 203.4 mm, y=38 mm, rod pair
    tangential offset +/-28.6 mm -> upper arm 129.9 mm, home pitch
    8.9 deg below horizontal
  effector rod anchors      radius 34.8 mm, y=-229.7 mm, offset +/-28.6
  forearm rod length        316.4 mm (anchor to anchor)
  arm azimuths (STEP XZ)    60, -60, 180 deg
Gazebo frame: (x, -z, y), z offset +300 mm, so azimuths negate and
pivot height z=0.358 m, effector home z=0.0703 m.
"""
import math

R_BASE = 0.075
R_EFF = 0.0348
L_UPPER = 0.1299
L_FORE = 0.3164
Z_BASE = 0.358          # pivot plane height in world (m)
ROD_OFFSET = 0.0286     # tangential half-spacing of each rod pair (m)
PHIS = [math.radians(a) for a in (-60, 60, 180)]
THETA_HOME = math.radians(8.86)   # upper-arm pitch below horizontal
EFF_HOME_Z = 0.0703               # effector anchor plane height at home


def elbow(theta, phi):
    r = R_BASE + L_UPPER * math.cos(theta)
    return (r * math.cos(phi), r * math.sin(phi),
            Z_BASE - L_UPPER * math.sin(theta))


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
