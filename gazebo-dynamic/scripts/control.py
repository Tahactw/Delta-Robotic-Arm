"""Control upgrade for the Delta pick-and-place robot (issue #5, Agent 2).

Pure-stdlib building blocks, wired into the dynamic base on main
(9589105, gazebo-dynamic/): ``PathSegment`` + ``DropPlanner`` are used by
``scripts/main.py``; the feedforward / anti-windup / backlash maths here
is mirrored in ``plugin/DeltaControl.cc`` (same constants), which also
logs per-phase torque, saturation, closure and tracking error.

1. ``SCurveProfile`` / ``PathSegment`` -- jerk-limited (7-segment S-curve)
   rest-to-rest motion with explicit (v, a, j) caps. Duration is *solved*
   from the caps; a profile swap at fixed duration can raise peak velocity
   and jerk (measured in CONTROL.md), so caps -- not duration -- are input.
2. ``gravity_inertia_feedforward`` -- gravity + inertia feedforward torque
   per upper arm from explicit masses/geometry, so PD feedback is not
   doing all the work. Approximation, documented below; calibrate the
   parameters against the integrated dynamic model, do not assume them.
3. ``TorqueController`` -- PD + feedforward with the 1.40 N*m cap kept
   exactly, conditional-integration anti-windup, and saturation logging.
4. ``BacklashCompensator`` -- approach-direction bias of half the deadband.
   The deadband itself is *not* removed or shrunk (no cheating physics).
5. ``DropPlanner`` -- per-colour drop-point spread inside the box interior
   plus a lower release height, so cubes do not stack at one offset point.
6. ``ActuatorModel`` -- opt-in control realism (issue #56): command
   delay, deadband, rate limit, first-order actuator lag and encoder
   quantization between the commanded and applied joint angles, so
   sim-to-real tuning is measured against a non-ideal actuator.
   Off by default in main.py; validated seed path unchanged.
7. ``PhaseLogger`` -- per-phase torque / saturation / closure-error /
   tracking-error records and summary, for before/after comparison on
   identical seeds. It only records numbers it is given; verified-sort
   counts must still come from final cube poses in the simulator.

Theta convention matches ``scripts/kinematics.py``: q = 0 is the upper
arm horizontal pointing radially out, positive q lowers the elbow, so
the gravity holding torque is ``-m*g*r*cos(q)`` (negative: gravity
assists increasing q).
"""
import math
from dataclasses import dataclass, field

TORQUE_CAP_NM = 1.40  # issue #5: cap stays exactly; never raise to "fix" saturation


def _require_finite(name, value):
    """Reject NaN/inf before it can poison controller state (#58).

    A single NaN error used to saturate the torque output and leave
    ``TorqueController.integral`` NaN forever, so every later good step
    stayed saturated; NaN also slips past ``<= 0`` validation checks.
    The plugin mirror (DeltaControl.cc) fails safe with zero torque
    instead of raising, because it runs inside the physics step.
    """
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return float(value)


# --------------------------------------------------------------------------
# 1. Jerk-limited S-curve profile (rest to rest, symmetric)
# --------------------------------------------------------------------------
class SCurveProfile:
    """Rest-to-rest scalar profile with |v|<=vmax, |a|<=amax, |j|<=jmax.

    Handles all regimes: cruise at vmax (with or without reaching amax),
    no cruise reaching amax, and short moves reaching neither.
    ``sample(t)`` returns ``(s, v, a, j)``; jerk is piecewise constant and
    bounded by jmax everywhere, including at segment joins (unlike cubic
    smoothstep, whose jerk steps from -12*d/T**3 inside to 0 outside).
    """

    def __init__(self, distance, vmax, amax, jmax):
        if vmax <= 0 or amax <= 0 or jmax <= 0:
            raise ValueError("vmax/amax/jmax must be positive")
        self.sign = 1.0 if distance >= 0 else -1.0
        d = abs(float(distance))
        self.distance = float(distance)
        self.vmax, self.amax, self.jmax = float(vmax), float(amax), float(jmax)
        if d == 0.0:
            self._phases = []  # (duration, jerk)
            self.duration = 0.0
            self.peak_velocity = self.peak_acceleration = 0.0
            return
        tj, ta, tv = self._solve(d)
        j = self.jmax
        # accel: +j, 0, -j ; cruise: 0 ; decel: -j, 0, +j
        self._phases = [(tj, j), (ta, 0.0), (tj, -j), (tv, 0.0),
                        (tj, -j), (ta, 0.0), (tj, j)]
        self._phases = [(dt, jj) for dt, jj in self._phases if dt > 0.0]
        self.duration = sum(dt for dt, _ in self._phases)
        self.peak_acceleration = j * tj
        self.peak_velocity = self.peak_acceleration * (tj + ta)

    def _solve(self, d):
        """Return (tj, ta, tv): jerk-phase, const-accel, cruise durations."""
        vmax, amax, j = self.vmax, self.amax, self.jmax
        # Try cruise at vmax.
        if vmax >= amax * amax / j:
            tj = amax / j
            ta = vmax / amax - tj
        else:  # vmax reached before amax: triangular acceleration
            tj = math.sqrt(vmax / j)
            ta = 0.0
        accel_dist = vmax * (2.0 * tj + ta) / 2.0
        if 2.0 * accel_dist <= d:
            return tj, ta, (d - 2.0 * accel_dist) / vmax
        # No cruise. Reach amax if the move is long enough:
        # at ta=0, tj=amax/j: d = 2 * amax * tj**2.
        tj_full = amax / j
        if d >= 2.0 * amax * tj_full ** 2:
            # d = amax*(tj+ta)*(2*tj+ta)  -> solve quadratic in ta
            # ta^2 + 3*tj*ta + (2*tj^2 - d/amax) = 0
            b = 3.0 * tj_full
            c = 2.0 * tj_full ** 2 - d / amax
            ta = (-b + math.sqrt(b * b - 4.0 * c)) / 2.0
            return tj_full, max(ta, 0.0), 0.0
        # Short move: neither vmax nor amax reached, ta = tv = 0,
        # d = 2 * j * tj**3.
        return (d / (2.0 * j)) ** (1.0 / 3.0), 0.0, 0.0

    def sample(self, t):
        if not self._phases or t <= 0.0:
            return (0.0, 0.0, 0.0, 0.0)
        if t >= self.duration:
            return (self.distance, 0.0, 0.0, 0.0)
        s = v = a = 0.0
        remaining = float(t)
        for dt, jerk in self._phases:
            step = min(remaining, dt)
            s += v * step + 0.5 * a * step ** 2 + jerk * step ** 3 / 6.0
            v += a * step + 0.5 * jerk * step ** 2
            a += jerk * step
            remaining -= step
            if remaining <= 0.0:
                return (self.sign * s, self.sign * v,
                        self.sign * a, self.sign * jerk)
        return (self.distance, 0.0, 0.0, 0.0)  # pragma: no cover


def move_duration(distance, vmax):
    """Baseline quintic move duration: max(0.35, 1.875*d/vmax).

    The seed 7+42 gate at f2056e0 failed when S-curve caps solved
    their own duration (long moves faster/higher peak acceleration,
    short moves slower), shifting intercept and cycle timing until
    cubes passed the pick window unpicked. main.py time-scales the
    S-curve profile to this duration, restoring baseline timing.
    """
    if vmax <= 0:
        raise ValueError("vmax must be positive")
    return max(0.35, 1.875 * abs(float(distance)) / float(vmax))


class PathSegment:
    """Straight-line 3D move p0 -> p1 driven by an SCurveProfile.

    Caps are on path speed / acceleration / jerk. ``at(t)`` returns
    ``(pos, vel, acc)`` tuples, ready to feed IK + feedforward.
    """

    def __init__(self, p0, p1, vmax, amax, jmax):
        self.p0 = tuple(float(x) for x in p0)
        self.p1 = tuple(float(x) for x in p1)
        delta = tuple(b - a for a, b in zip(self.p0, self.p1))
        self.length = math.sqrt(sum(x * x for x in delta))
        self._dir = (tuple(x / self.length for x in delta)
                     if self.length > 0 else (0.0, 0.0, 0.0))
        self.profile = SCurveProfile(self.length, vmax, amax, jmax)
        self.duration = self.profile.duration

    def at(self, t):
        s, v, a, _j = self.profile.sample(t)
        pos = tuple(p + d * s for p, d in zip(self.p0, self._dir))
        vel = tuple(d * v for d in self._dir)
        acc = tuple(d * a for d in self._dir)
        return pos, vel, acc


# --------------------------------------------------------------------------
# 2. Gravity / inertia feedforward
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class FeedforwardParams:
    """Explicit masses/geometry. Defaults are the dynamic model values
    in ``scripts/gen_world.py`` on main 9589105: upper arm 0.112 kg
    (COM at mid-arm, inertia 8e-4), rods 0.019 kg each, platform
    0.055 kg, cube 0.05 kg, L1 0.1299 m. They are inputs, not
    assumptions baked into the maths."""
    upper_arm_mass: float = 0.112      # kg, per arm (gen_world upper{i})
    upper_arm_com: float = 0.06495     # m from pivot (half of L1 0.1299)
    upper_arm_inertia: float = 0.0008  # kg*m^2 (gen_world inertia)
    rod_mass: float = 0.019            # kg, each of 2 rods per arm
    effector_mass: float = 0.055       # kg, platform, shared by 3 arms
    payload_mass: float = 0.05         # kg, cube (50 g baseline; 0.5 design)
    l_upper: float = 0.1299            # m, L1
    gravity: float = 9.81


def gravity_inertia_feedforward(thetas, theta_ddots, params=FeedforwardParams()):
    """Feedforward torque (N*m) per arm: gravity holding + inertia.

    Model (approximation, stated plainly): upper arm as mass at its COM;
    rods + effector + payload as an equivalent tip mass per arm
    (2 rods + (effector+payload)/3) acting at L_UPPER. This ignores
    forearm angle variation and loop-closure coupling, which the dynamic
    plugin's measured closure error will expose; it removes the bulk
    gravity/inertia load from PD, it does not replace feedback.
    """
    p = params
    tip_mass = 2.0 * p.rod_mass + (p.effector_mass + p.payload_mass) / 3.0
    inertia = (p.upper_arm_inertia
               + p.upper_arm_mass * p.upper_arm_com ** 2
               + tip_mass * p.l_upper ** 2)
    torques = []
    for theta, theta_ddot in zip(thetas, theta_ddots):
        theta = _require_finite("theta", theta)
        theta_ddot = _require_finite("theta_ddot", theta_ddot)
        gravity_torque = -p.gravity * math.cos(theta) * (
            p.upper_arm_mass * p.upper_arm_com + tip_mass * p.l_upper)
        torques.append(gravity_torque + inertia * theta_ddot)
    return torques


# --------------------------------------------------------------------------
# 3. PD + feedforward with cap and anti-saturation
# --------------------------------------------------------------------------
class TorqueController:
    """One joint: tau = clamp(kp*e + kd*edot + ki*integral + tau_ff).

    Anti-saturation: conditional integration -- the integrator freezes
    while the output is saturated and the error would push it further
    into saturation. The cap is a hard limit, never exceeded in output.
    Saturation time is accumulated for per-phase reporting.
    """

    def __init__(self, kp, kd, ki=0.0, cap=TORQUE_CAP_NM):
        self.kp = _require_finite("kp", kp)
        self.kd = _require_finite("kd", kd)
        self.ki = _require_finite("ki", ki)
        self.cap = _require_finite("cap", cap)
        if self.cap <= 0:
            raise ValueError("cap must be positive")
        self.integral = 0.0
        self.saturated_time = 0.0
        self.total_time = 0.0

    def step(self, error, error_dot, feedforward, dt):
        error = _require_finite("error", error)
        error_dot = _require_finite("error_dot", error_dot)
        feedforward = _require_finite("feedforward", feedforward)
        dt = _require_finite("dt", dt)
        if dt <= 0:
            raise ValueError("dt must be positive")
        raw = (self.kp * error + self.kd * error_dot
               + self.ki * self.integral + feedforward)
        tau = max(-self.cap, min(self.cap, raw))
        saturated = tau != raw
        self.total_time += dt
        if saturated:
            self.saturated_time += dt
        # Integrate unless saturated in the direction of the error.
        if not (saturated and error * raw > 0):
            self.integral += error * dt
        return tau

    @property
    def saturation_fraction(self):
        return (self.saturated_time / self.total_time
                if self.total_time > 0 else 0.0)


# --------------------------------------------------------------------------
# 4. Backlash compensation (bias only; deadband stays)
# --------------------------------------------------------------------------
class BacklashCompensator:
    """Command bias of half the deadband in the approach direction.

    On a direction reversal the joint must traverse the deadband before
    the load moves; biasing the command by deadband/2 in the new approach
    direction centres the load in the deadband instead of leaving it at
    one edge. The physical deadband width is unchanged.
    """

    def __init__(self, deadband):
        self.deadband = _require_finite("deadband", deadband)
        if self.deadband < 0:
            raise ValueError("deadband must be >= 0")
        self._direction = 0  # last approach direction: -1, 0, +1

    def compensate(self, target, current):
        target = _require_finite("target", target)
        current = _require_finite("current", current)
        delta = target - current
        if delta > 0:
            self._direction = 1
        elif delta < 0:
            self._direction = -1
        return target + self._direction * self.deadband / 2.0


# --------------------------------------------------------------------------
# 5. Placement: spread drop points, lower release
# --------------------------------------------------------------------------
class DropPlanner:
    """Grid of drop points inside a box interior, filled before stacking.

    ``centre``/``interior`` are (x, y) box centre and inner size (m);
    points keep a cube half-width plus ``margin`` from the walls. Index n
    walks the grid; only after the grid is full does the release height
    rise by one cube height per layer (no early high stack at one point,
    the seed-7 failure mode). Release height is explicit and lower than
    the current fixed 0.110 m drop in main.py if the caller passes so --
    the caller owns confirming clearance against the real box height.
    """

    def __init__(self, centre, interior, cube_size, release_z,
                 margin=0.004):
        usable = [interior[i] - cube_size - 2.0 * margin for i in range(2)]
        if min(usable) < 0:
            raise ValueError("box interior too small for cube + margin")
        counts = [max(1, int(u // (cube_size + margin)) + 1) for u in usable]
        self._points = []
        for iy in range(counts[1]):
            for ix in range(counts[0]):
                offsets = []
                for i, count in enumerate(counts):
                    if count == 1:
                        offsets.append(0.0)
                    else:
                        offsets.append(-usable[i] / 2.0
                                       + usable[i] * (ix if i == 0 else iy)
                                       / (count - 1))
                self._points.append((centre[0] + offsets[0],
                                     centre[1] + offsets[1]))
        self.cube_size = float(cube_size)
        self.release_z = float(release_z)

    @property
    def grid_size(self):
        return len(self._points)

    def drop_point(self, index):
        if index < 0:
            raise ValueError("index must be >= 0")
        x, y = self._points[index % len(self._points)]
        layer = index // len(self._points)
        return (x, y, self.release_z + layer * self.cube_size)


# --------------------------------------------------------------------------
# 6. Per-phase logging for before/after comparison
# --------------------------------------------------------------------------
@dataclass
class PhaseLogger:
    """Records measured samples only; summaries are computed from them."""
    cap: float = TORQUE_CAP_NM
    _samples: list = field(default_factory=list)

    def record(self, phase, torque, closure_error=None, tracking_error=None):
        self._samples.append((phase, float(torque), closure_error,
                              tracking_error))

    def summary(self):
        phases = {}
        for phase, torque, closure, tracking in self._samples:
            entry = phases.setdefault(phase, {
                "samples": 0, "saturated": 0, "max_abs_torque": 0.0,
                "max_closure_error": None, "max_tracking_error": None})
            entry["samples"] += 1
            if abs(torque) >= self.cap:
                entry["saturated"] += 1
            entry["max_abs_torque"] = max(entry["max_abs_torque"],
                                          abs(torque))
            for key, value in (("max_closure_error", closure),
                               ("max_tracking_error", tracking)):
                if value is not None:
                    entry[key] = (abs(value) if entry[key] is None
                                  else max(entry[key], abs(value)))
        for entry in phases.values():
            entry["saturation_fraction"] = (
                entry["saturated"] / entry["samples"])
        return phases


# --------------------------------------------------------------------------
# 7. Actuator realism (issue #56)
# --------------------------------------------------------------------------
class ActuatorModel:
    """Non-ideal actuator between commanded and applied joint angles.

    Models, in signal order: transport/command delay (buffered),
    deadband (small command changes ignored, as with gear play /
    driver dead zone), rate limit (max joint speed the drive can
    follow), first-order lag (motor + current-loop bandwidth, time
    constant ``tau_s``), and encoder quantization of the applied
    angle. Commands are the 3-joint Delta vector; non-finite or
    wrong-dimension inputs and parameters are rejected before any
    state changes, and quantization never pushes a step past the
    rate limit. Deterministic and pure-stdlib, so the same model
    can run
    in unit tests, in the Gazebo loop, and later against real
    hardware logs. Defaults are mild (a healthy servo drive); the
    point is measuring tracking degradation, not breaking control.
    """

    def __init__(self, tau_s=0.03, rate_limit_rad_s=8.0, deadband_rad=0.001,
                 quantization_rad=0.0005, delay_s=0.01):
        # NaN slips past the range checks below, so finite first.
        self.tau_s = _require_finite("tau_s", tau_s)
        self.rate_limit = _require_finite("rate_limit_rad_s",
                                          rate_limit_rad_s)
        self.deadband = _require_finite("deadband_rad", deadband_rad)
        self.quantization = _require_finite("quantization_rad",
                                            quantization_rad)
        self.delay_s = _require_finite("delay_s", delay_s)
        if self.tau_s < 0 or self.rate_limit <= 0 or self.deadband < 0 \
                or self.quantization < 0 or self.delay_s < 0:
            raise ValueError("actuator parameters must be non-negative "
                             "(rate limit positive)")
        self._applied = None      # list[float], set on first command
        self._buffer = []         # [(release_time, command list)]
        self._t = 0.0
        self._held = None         # last command past the deadband

    @staticmethod
    def _validate_q(q, name="q_cmd"):
        """3 finite joint values, or ValueError; state untouched."""
        try:
            values = [float(v) for v in q]
        except (TypeError, ValueError):
            raise ValueError(
                f"{name} must be 3 finite joint values") from None
        if len(values) != 3:
            raise ValueError(
                f"{name} must have 3 joint values, got {len(values)}")
        return [_require_finite(name, v) for v in values]

    def reset(self, q=None):
        pose = self._validate_q(q, "q") if q is not None else None
        self._applied = list(pose) if pose is not None else None
        self._buffer = []
        self._t = 0.0
        self._held = list(pose) if pose is not None else None

    def step(self, q_cmd, dt):
        """Advance by ``dt`` seconds toward ``q_cmd``; return applied q."""
        cmd = self._validate_q(q_cmd)
        dt = _require_finite("dt", dt)
        if dt < 0:
            raise ValueError("dt must be non-negative")
        if self._applied is None:
            # First command defines the starting pose: no artificial
            # jump from an invented zero pose.
            self._applied = list(cmd)
            self._held = list(cmd)
            return list(self._applied)
        self._t += float(dt)
        self._buffer.append((self._t + self.delay_s, cmd))
        target = self._held
        while self._buffer and self._buffer[0][0] <= self._t + 1e-12:
            target = self._buffer.pop(0)[1]
        # Deadband: ignore command changes smaller than the dead zone.
        held = []
        for new, old in zip(target, self._held):
            held.append(new if abs(new - old) >= self.deadband else old)
        self._held = held
        if dt == 0:
            return list(self._applied)
        alpha = 1.0 if self.tau_s == 0 else 1.0 - math.exp(-dt / self.tau_s)
        max_step = self.rate_limit * dt
        applied = []
        for cur, goal in zip(self._applied, self._held):
            nxt = cur + alpha * (goal - cur)
            step = max(-max_step, min(max_step, nxt - cur))
            val = cur + step
            if self.quantization:
                val = round(val / self.quantization) * self.quantization
                # Rounding after the rate clamp could overshoot
                # rate_limit*dt by up to quantization/2. Step one
                # quantum back toward cur: still on the encoder
                # grid, and the rate limit stays a hard bound.
                if val > cur + max_step:
                    val -= self.quantization
                elif val < cur - max_step:
                    val += self.quantization
                val = max(cur - max_step, min(cur + max_step, val))
            applied.append(val)
        self._applied = applied
        return list(applied)
