#!/usr/bin/env python3
"""Parameterised throughput/payload scenarios for gazebo-dynamic (#6).

Single source of truth so world generation, the controller and the
sweep scorer cannot drift apart.  Before this module the dynamic base
hardcoded, in three places each: 3 colours (gen_world cube/boxbin,
main HSV/BOX/counts), 40 mm / 50 g cubes (gen_world cube(), plugin
suction gravity comp 0.05 kg + 8 N cap + 20 mm half-size target),
spawn x=-0.65-0.46*i on a 3.6 m belt (gen_world world()), two place
slots per colour (main SLOTS) and a 70 s sim budget (main --max-sim).

Environment variables (all optional; defaults reproduce the validated
seed-7/42 scene exactly -- 6 cubes, 100 mm/s belt, 50 g, 40 mm,
3 colours; gen_world output for the default scenario is byte-identical
to the pre-#6 generator):

  SEED            random seed                         (7)
  CUBES           cubes in the stream                 (6)
  BELT_SPEED      belt speed, m/s (BELT also read)    (0.10)
  N_COLORS        3 (red/green/blue) or 4 (+yellow)  (3)
  CUBE_MASS_G     cube mass, grams, 10..500           (50)
  CUBE_SIZE_MM    cube edge, mm, 20..50               (40)
  MIXED_SIZES     1 = cycle 32/40/48 mm edges         (0)
  ARRIVAL_GAP_S   seconds between cubes; spacing = belt_speed * gap
                  so throughput is comparable across belt speeds.
                  Unset = legacy 0.46 m spacing (4.6 s at 100 mm/s).
  SPACING_JITTER  fractional spacing jitter, 0..0.9   (0.15 with gap)
  SPEED_SCALE     controller move-speed multiplier    (1.0)

Honesty limits: this module only describes scenarios and computes
analytic bounds.  It produces no success counts; verified counts come
from final cube poses in a Gazebo run (see score_run.py).
"""
import math
import os
import random

# colour -> RGB (SDF material).  First three are the validated dynamic
# values; yellow is the 4th colour (hue between red and green so the
# HSV ranges in main.py stay disjoint).
COLORS = {
    "red": (0.85, 0.08, 0.08),
    "green": (0.08, 0.70, 0.15),
    "blue": (0.08, 0.25, 0.90),
    "yellow": (0.95, 0.80, 0.10),
}
COLOR_ORDER = ["red", "green", "blue", "yellow"]

BELT_TOP_Z = 0.18        # conveyor top surface (gen_world)
BOX_Y = -0.165           # bin centre y (sorting table)
BOX_Z = 0.22             # bin model pose z (gen_world boxbin)
BOX_WALL_H = 0.055
BOX_WALL_T = 0.006
BOX_FLOOR_TOP_Z = BOX_Z + BOX_WALL_T   # 0.226, cubes rest here
PLACE_Z = 0.36           # carry height over bins (main BOX z)
# Place slots: the two baseline-proven offsets (PR #11 restored them
# after the 2x2 DropPlanner grid failed the seed gate).  Longer
# streams stack further layers at these slots.  Carry/place heights
# rise one cube edge per layer but are CAPPED: uncapped, layer 3
# carry z=0.48 at the green slot is outside the IK workspace
# (ik_angles None), and Dash's measured re-gate 2026-12-25 crashed
# deterministically there (cube 19, 7th green, SIGABRT t=171.894 s,
# no run_result.json).  Caps are IK-finite at every box/slot for
# 3 and 4 colours (checked in validate()); at layer 3 / 40 mm the
# capped place z=0.42 puts the cube centre target 4 mm below its
# resting centre, i.e. a gentle set-down instead of a 16 mm drop.
SLOT_XY = [(-0.018, -0.005), (0.016, 0.012)]
# Carry height never rises with the stack.  The held cube bottom at
# platform z=0.36 is ~0.278 m, clearing the layer-0 stack top
# (0.266 m) and bin wall top (0.275 m); raising carry to 0.40 m for
# layer 1 commanded q 0.12-0.36 rad past Q_MIN at every slot (joint
# saturation, closure error 2.84 mm vs 0.35 mm on seeds, Dash
# re-gate 2026-12-25: verified 16/20, dropped 3 + missed_pick 1).
# Layer >= 2 place points (z>=0.40) exceed Q_MIN by 0.3-0.8 rad:
# stacking beyond layer 1 (4 cubes/colour) is outside the joint
# limits at these slots and is NOT claimed, however the stream is
# parameterised.  Caps remain as crash guards for such streams.
CARRY_Z_MAX = PLACE_Z
PLACE_Z_MAX = 0.42
MAX_CLAIMED_PER_COLOR = 4   # layer 1 max; see above
SPAWN_X0 = -0.65         # first cube spawn x (gen_world)
LEGACY_SPACING_M = 0.46
BELT_DOWNSTREAM_X = 0.55  # belt span -3.05..0.55 at legacy length
LEGACY_BELT_LENGTH_M = 3.6

# Delta geometry (STEP-measured, mirrors kinematics.py) for reach and
# joint-limit checks.  Joint limits are gen_world motor0..2 axis limits.
_RB, _RP, _L1, _L2, _ZB = 0.07465, 0.0347, 0.1299, 0.3157, 0.62
_PHIS = [math.radians(a) for a in (90.0, 210.0, 330.0)]
Q_MIN, Q_MAX = -0.35, 1.45

# Controller cycle for the DYNAMIC base.  The move-phase sum from
# main.py move() timings (minimum-jerk T = max(0.35,
# 1.875*dist/vmax)): approach .46 + descend .59 + grip dwell .15 +
# lift .53 + carry .94 + place .42 + release dwell .35 + return
# home .86 = 3.78 s, + 0.50 s dwell = 4.28 s.  That sum is NOT the
# effective service cycle: Dash's measured sweep --gazebo --quick
# (2026-12-24, 150 mm/s, 200 g, gap 4.6 s, 20 cubes, 4 colours,
# seed 7) FAILED -- verified 1/20, sorted 4/20, dropped 19, vision
# tracks 16/20, measured 7.57 s/cube.  The move sum omits vision
# search/confirmation, intercept tracking, dynamics settling,
# stacking places and failed-pick recovery, so it underestimates
# the cycle by ~77%.  Feasibility therefore uses the MEASURED
# effective cycle; 4.28 s survives only as the move-phase floor.
MOVE_S = 3.78
DWELL_S = 0.50
MOVE_CYCLE_S = MOVE_S + DWELL_S     # 4.28 s move phases only
# Dash re-gate 2026-12-25 at 100 mm/s, 50 g, gap 9.0 s, 20 cubes,
# 3 colours completed without crashing but verified only 16/20
# (dropped 3, missed_pick 1, saturation 10.41%, closure 2.84 mm)
# at a measured 8.73 s/cube: cycle grows with stacking, and gap
# 9.0 s with 15% spacing jitter gives effective gaps down to
# 7.65 s, below the cycle.  That 20-cube claim is withdrawn.
MEASURED_CYCLE_S = 8.73             # Dash measured, 2026-12-25
CYCLE_S = MEASURED_CYCLE_S          # effective cycle, SPEED_SCALE=1
# Verified operating point: 12 cubes = 4/colour = layer 1 max
# (joint-limit bound above); gap 11.0 s, jittered minimum 9.35 s,
# exceeds the measured 8.73 s cycle even after slower stacked
# moves in main.py.  Ceiling 60/11.0 = 5.5 cubes/min.
# MEASURED-VERIFIED by Dash's gate 2026-12-25 (PR #10 merged
# 2691c363): 12/12 verified, cycle 10.36 s/cube (arrival-bound),
# saturation 0.79%, seeds 7+42 6/6.
REGATE = {"belt_speed": 0.100, "mass_g": 50, "arrival_gap_s": 11.0,
          "cubes": 12, "n_colors": 3}
TORQUE_CAP_NM = 1.40                # plugin output-shaft hard limit
G = 9.81
# Pick window in main.py: tracking accepts x > -0.19, detections with
# x >= 0.16 are discarded, so a cube is pickable for 0.35 m of travel.
PICK_WINDOW_M = 0.35


def _f(env, name, default):
    return float(env.get(name, default))


def _i(env, name, default):
    return int(env.get(name, default))


def ik_angles(p):
    """Joint angles (rad) for platform centre p, or None if unreachable.

    Pure-stdlib mirror of kinematics.ik so scenario/tests need no
    numpy; tests cross-check the two where numpy is available.
    """
    qs = []
    for phi in _PHIS:
        ux, uy = math.cos(phi), math.sin(phi)
        tx, ty = -uy, ux
        dx = p[0] + _RP * ux - _RB * ux
        dy = p[1] + _RP * uy - _RB * uy
        dz = p[2] - _ZB
        du = dx * ux + dy * uy
        dt = dx * tx + dy * ty
        if abs(dt) >= _L2:
            return None
        l2e = math.sqrt(_L2 ** 2 - dt ** 2)
        c = (_L1 ** 2 + du ** 2 + dz ** 2 - l2e ** 2) / (2 * _L1)
        r2 = du ** 2 + dz ** 2
        h2 = r2 - c ** 2
        if h2 < 0 or r2 == 0:
            return None
        h = math.sqrt(h2)
        base = (c * du / r2, c * dz / r2)
        perp = (h * -dz / r2, h * du / r2)
        cands = [(base[0] + perp[0], base[1] + perp[1]),
                 (base[0] - perp[0], base[1] - perp[1])]
        a, negb = max(cands, key=lambda v: v[0])
        qs.append(math.atan2(-negb, a))
    return qs


def reachable(p):
    """True if p has an IK solution inside the motor joint limits."""
    qs = ik_angles(p)
    return qs is not None and all(Q_MIN <= q <= Q_MAX for q in qs)


class Scenario:
    """One parameterised stream of cubes."""

    def __init__(self, env=None):
        env = os.environ if env is None else env
        self.seed = _i(env, "SEED", 7)
        self.cubes = _i(env, "CUBES", 6)
        self.belt_speed = _f(env, "BELT_SPEED", env.get("BELT", 0.10))
        self.n_colors = _i(env, "N_COLORS", 3)
        self.mass_kg = _f(env, "CUBE_MASS_G", 50) / 1000.0
        self.size_m = _f(env, "CUBE_SIZE_MM", 40) / 1000.0
        self.mixed_sizes = env.get("MIXED_SIZES", "0") == "1"
        gap = env.get("ARRIVAL_GAP_S")
        self.arrival_gap_s = float(gap) if gap else None
        self.spacing_jitter = _f(env, "SPACING_JITTER",
                                 0.15 if self.arrival_gap_s else 0.0)
        self.speed_scale = _f(env, "SPEED_SCALE", 1.0)
        self.validate()

    def validate(self):
        if not 1 <= self.cubes <= 64:
            raise ValueError(f"CUBES {self.cubes} outside 1..64")
        if not 0.01 <= self.belt_speed <= 0.30:
            raise ValueError(
                f"BELT_SPEED {self.belt_speed} outside 0.01..0.30 m/s")
        if self.n_colors not in (3, 4):
            raise ValueError(f"N_COLORS {self.n_colors} must be 3 or 4")
        if not 0.010 <= self.mass_kg <= 0.500:
            raise ValueError(
                f"CUBE_MASS_G {self.mass_kg*1000:.0f} outside 10..500 g "
                "(500 g is the design payload)")
        if not 0.020 <= self.size_m <= 0.050:
            raise ValueError(
                f"CUBE_SIZE_MM {self.size_m*1000:.0f} outside 20..50 mm "
                "(bin inner width is 93 mm at 3 colours, 78 mm at 4)")
        if self.arrival_gap_s is not None \
                and not 0.5 <= self.arrival_gap_s <= 30:
            raise ValueError(
                f"ARRIVAL_GAP_S {self.arrival_gap_s} outside 0.5..30 s")
        if not 0.0 <= self.spacing_jitter <= 0.9:
            raise ValueError("SPACING_JITTER outside 0..0.9")
        if not 0.5 <= self.speed_scale <= 2.0:
            raise ValueError("SPEED_SCALE outside 0.5..2.0")
        for color, (bx, by) in self.box_centers().items():
            for z in (PLACE_Z, PLACE_Z - 0.040):
                if not reachable((bx, by, z)):
                    raise ValueError(
                        f"box place point for {color} at x={bx} z={z} "
                        "unreachable or outside joint limits")
        # Every slot carry/place point this stream will command must
        # be IK-finite, and the stack must fit under the height caps.
        # (Stacked layers already command q past Q_MIN -- pre-existing
        # for layer >= 1, the joint saturates at its limit -- so this
        # checks finiteness, the hard crash boundary, not limits.)
        # Validating only box centres at PLACE_Z missed the layer-3
        # green carry point that crashed Dash's 2026-12-25 re-gate.
        size = 0.048 if self.mixed_sizes else self.size_m
        per_color = -(-self.cubes // self.n_colors)
        max_layer = (per_color - 1) // len(SLOT_XY)
        # Capped place must not press the cube into the stack:
        # centre target PLACE_Z_MAX-0.038-size/2 >= resting centre
        # BOX_FLOOR_TOP_Z+max_layer*size+size/2, 10 mm tolerance.
        if PLACE_Z_MAX - 0.038 - size / 2 < \
                BOX_FLOOR_TOP_Z + max_layer * size + size / 2 - 0.010:
            raise ValueError(
                f"{per_color} cubes/colour stacks to layer "
                f"{max_layer}, above the capped place height "
                f"{PLACE_Z_MAX} m at {size*1000:.0f} mm cubes; "
                "reduce CUBES or add colours")
        for color in self.colors:
            for count in range(per_color):
                for point in self.slot_points(color, count):
                    if ik_angles(point) is None:
                        raise ValueError(
                            f"slot point {point} for {color} count "
                            f"{count} is outside the IK workspace")

    # -- layout ------------------------------------------------------
    @property
    def colors(self):
        return COLOR_ORDER[:self.n_colors]

    def box_centers(self):
        """{color: (x, y)}; the 3-colour layout is the validated one.

        4 colours use 90 mm bins on a 95 mm pitch (centres +-0.1425,
        +-0.0475): a 105 mm bin on the legacy 115 mm pitch would put
        the outer place points at x=+-0.1725, where IK needs
        q=91 deg at place height -- past the 83 deg (1.45 rad) motor
        limit.  At 95 mm pitch the worst place angle is 81.8 deg.
        """
        if self.n_colors == 3:
            xs = {"red": -0.115, "green": 0.0, "blue": 0.115}
        else:
            xs = {c: -0.1425 + 0.095 * i
                  for i, c in enumerate(self.colors)}
        return {c: (xs[c], BOX_Y) for c in self.colors}

    def box_width(self):
        return 0.105 if self.n_colors == 3 else 0.090

    def slot_points(self, color, count):
        """(carry, place) platform points for the count-th cube of
        a colour (0-based).  Counts 0/1 are exactly the validated
        seed-gate points; higher counts stack layers at the same
        slots with capped heights (see CARRY_Z_MAX)."""
        bx, by = self.box_centers()[color]
        sx, sy = SLOT_XY[count % len(SLOT_XY)]
        layer = count // len(SLOT_XY)
        size = 0.048 if self.mixed_sizes else self.size_m
        carry_z = min(PLACE_Z + layer * size, CARRY_Z_MAX)
        place_z = min(PLACE_Z - 0.040 + layer * size, PLACE_Z_MAX)
        return ((bx + sx, by + sy, carry_z),
                (bx + sx, by + sy, place_z))

    def verified_z_max(self):
        """Highest resting centre z that still counts as verified:
        the legacy 0.34 m bound, extended to the top stacked layer
        this stream actually places (20 cubes/3 colours rests at
        0.366 m, which the legacy bound scored out-of-bounds)."""
        per_color = -(-self.cubes // self.n_colors)
        layers = -(-per_color // len(SLOT_XY))
        size = 0.048 if self.mixed_sizes else self.size_m
        return max(0.34, BOX_FLOOR_TOP_Z + (layers - 0.15) * size)

    def cube_size(self, i):
        if self.mixed_sizes:
            return (0.032, 0.040, 0.048)[i % 3]
        return self.size_m

    def cube_inertia(self, i):
        """Solid-cube inertia about a centre axis, kg m^2.

        The validated 50 g / 40 mm cube keeps its legacy hardcoded
        1.3e-5 so the default world is unchanged.
        """
        if self.mass_kg == 0.05 and self.cube_size(i) == 0.04:
            return 1.3e-5
        s = self.cube_size(i)
        return self.mass_kg * s * s / 6.0

    def stream(self):
        """Deterministic cube list: dicts with name/color/x/size/mass.

        Colour cycles in spawn order (cube_i_<color>), first cube at
        x=-0.65 m, later cubes upstream by the spacing.  Lateral y and
        yaw are drawn in gen_world (seeded there) so the default scene
        keeps its exact validated placement.  Spacing jitter uses its
        own RNG so it cannot perturb that placement sequence.
        """
        rng = random.Random(self.seed)
        out, x = [], SPAWN_X0
        for i in range(self.cubes):
            color = self.colors[i % self.n_colors]
            out.append({
                "name": f"cube_{i}_{color}", "color": color,
                "x": x, "size_m": self.cube_size(i),
                "mass_kg": self.mass_kg,
            })
            if self.arrival_gap_s is not None:
                spacing = self.belt_speed * self.arrival_gap_s
                spacing *= rng.uniform(1 - self.spacing_jitter,
                                       1 + self.spacing_jitter)
            else:
                spacing = LEGACY_SPACING_M
            x -= spacing
        return out

    def belt_length(self):
        """Belt length covering the whole stream plus run-out.

        Legacy belt is 3.6 m centred at x=-1.25 (span -3.05..0.55);
        the 6-cube legacy stream ends at x=-2.95, exactly 0.10 m from
        the upstream end.  Longer streams lengthen the belt upstream
        only, keeping the downstream end (pick zone) fixed at 0.55.
        """
        upstream = min(c["x"] for c in self.stream()) - 0.10
        return round(max(LEGACY_BELT_LENGTH_M,
                         BELT_DOWNSTREAM_X - upstream), 6)

    def belt_center_x(self):
        return round(BELT_DOWNSTREAM_X - self.belt_length() / 2.0, 6)

    def cycle_s(self):
        """Effective controller cycle at this SPEED_SCALE.

        Anchored to Dash's measured 8.73 s/cube at SPEED_SCALE=1
        (2026-12-25, stacked stream), not the 4.28 s move sum.  Scaling with
        SPEED_SCALE is an unmeasured assumption.
        """
        return MEASURED_CYCLE_S / self.speed_scale

    def max_sim_time(self):
        """Generous sim-time budget; 70 s for the default scene."""
        travel = (abs(min(c["x"] for c in self.stream())) + 0.3) \
            / self.belt_speed
        return max(70.0, travel + self.cubes * 2.0 + 20.0)

    # -- suction / payload bounds ------------------------------------
    def suction_force_cap_n(self):
        """Capped-force suction limit for this payload.

        The plugin hardcoded 0.05 kg gravity compensation and an 8 N
        cap: at 500 g the compensation alone was 10x too small and
        the cube would sag before the spring caught it.  Cap = weight
        + m * 12 m/s^2 of manoeuvre headroom, floored at the legacy
        8 N (so the default scene is unchanged).  Force model only,
        not airflow.
        """
        return max(8.0, self.mass_kg * (G + 12.0))

    def payload_torque_increment_nm(self):
        """Rough per-motor gravity torque added by the payload alone.

        Three motors share the load through an effective lever of
        half the upper-arm length.  Order-of-magnitude only: measured
        saturation at 50 g (~1% of samples) is dominated by the
        robot's own links and accelerations, not the payload.
        """
        return self.mass_kg * G * (_L1 / 2.0) / 3.0

    def manifest(self):
        return {
            "seed": self.seed, "cubes": self.cubes,
            "belt_speed_mps": self.belt_speed,
            "n_colors": self.n_colors,
            "cube_mass_kg": self.mass_kg, "cube_size_m": self.size_m,
            "mixed_sizes": self.mixed_sizes,
            "arrival_gap_s": self.arrival_gap_s,
            "speed_scale": self.speed_scale,
            "belt_length_m": round(self.belt_length(), 3),
            "boxes": {c: {"x": x, "y": y, "width_m": self.box_width()}
                      for c, (x, y) in self.box_centers().items()},
            "stream": self.stream(),
        }

    def env(self):
        """Environment dict that reproduces this scenario in a child."""
        e = {
            "SEED": str(self.seed), "CUBES": str(self.cubes),
            "BELT_SPEED": str(self.belt_speed),
            "N_COLORS": str(self.n_colors),
            "CUBE_MASS_G": str(self.mass_kg * 1000),
            "CUBE_SIZE_MM": str(self.size_m * 1000),
            "MIXED_SIZES": "1" if self.mixed_sizes else "0",
            "SPACING_JITTER": str(self.spacing_jitter),
            "SPEED_SCALE": str(self.speed_scale),
        }
        if self.arrival_gap_s is not None:
            e["ARRIVAL_GAP_S"] = str(self.arrival_gap_s)
        return e


def analytic_point(belt_speed, mass_g, arrival_gap_s, speed_scale=1.0):
    """Analytic feasibility of one sweep point.  NOT a measurement.

    Binding constraints, in the order they bite as speed/mass rise:
    1. jittered minimum arrival gap (gap x 0.85 at the default
       15% spacing jitter) < effective cycle (measured 8.73 s in
       the stacked regime; the 4.28 s
       move-phase sum underestimates it) -> the robot
       falls behind every cube; the 0.35 m pick window only absorbs
       a bounded lag, so a long stream misses picks whatever the
       belt speed.  Faster belt alone does not raise throughput.
    2. pick-window time 0.35/v shorter than approach+descend
       (~1.05 s) -> intercept cannot complete inside the window.
    3. suction force cap vs payload weight + manoeuvre accel.
    4. payload torque increment vs the 1.40 N m output cap.
    """
    sc = Scenario({"BELT_SPEED": str(belt_speed),
                   "CUBE_MASS_G": str(mass_g), "CUBES": "12",
                   "ARRIVAL_GAP_S": str(arrival_gap_s),
                   "N_COLORS": "3", "SPEED_SCALE": str(speed_scale)})
    spacing = belt_speed * arrival_gap_s
    weight = sc.mass_kg * G
    cap = sc.suction_force_cap_n()
    cycle = sc.cycle_s()
    window_s = PICK_WINDOW_M / belt_speed
    constraints = []
    if arrival_gap_s * (1 - sc.spacing_jitter) < cycle:
        constraints.append("arrival_gap_below_cycle")
    if window_s < 1.05 / speed_scale:
        constraints.append("pick_window_below_approach_descend")
    if weight > cap:
        constraints.append("suction_cap_below_weight")
    if sc.payload_torque_increment_nm() > TORQUE_CAP_NM:
        constraints.append("payload_torque_over_cap")
    return {
        "source": "analytic_model_not_gazebo",
        "belt_speed_mm_s": round(belt_speed * 1000),
        "cube_mass_g": mass_g,
        "arrival_gap_s": arrival_gap_s,
        "speed_scale": speed_scale,
        "spacing_mm": round(spacing * 1000),
        "cubes": 12,
        "cycle_s": round(cycle, 2),
        "pick_window_s": round(window_s, 2),
        "max_throughput_cubes_per_min": round(
            60.0 / max(cycle, arrival_gap_s), 1),
        "stream_length_m": round(
            abs(min(c["x"] for c in sc.stream())) + 0.3, 2),
        "belt_length_m": round(sc.belt_length(), 2),
        "suction_cap_n": round(cap, 2),
        "payload_weight_n": round(weight, 2),
        "suction_margin_x": round(cap / weight, 2),
        "payload_torque_increment_nm": round(
            sc.payload_torque_increment_nm(), 3),
        "torque_cap_nm": TORQUE_CAP_NM,
        "feasible_analytic": not constraints,
        "binding_constraints": ";".join(constraints) or "none",
    }
