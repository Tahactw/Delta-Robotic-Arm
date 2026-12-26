"""Pure ROS2<->Gazebo bridge conversions for the Delta robot (#85).

No rclpy / gz imports here: every rule that can reject a bad command is
unit-testable with the stdlib alone, and bridge_node.py stays a thin
transport shell. Same fail-safe class as #58/#67: a non-finite or
out-of-limit joint command must never reach the plugin, where NaN
would poison the integrator.
"""
import math

JOINT_NAMES = ("motor0", "motor1", "motor2")
# Reachable q range measured from scripts/kinematics.py ik() over the
# workspace box x,y in [-0.12, 0.12], z in [0.20, 0.40]:
# min -0.83 rad, max 1.84 rad. Limits keep a small margin outside it.
Q_MIN, Q_MAX = -0.9, 1.9
TORQUE_CAP_NM = 1.40  # plugin hard cap; URDF effort limit mirrors it
MAX_NAME_LEN = 64


def validate_joint_cmd(values):
    """Return (q0, q1, q2) floats, or raise ValueError.

    Accepts any sequence of exactly three finite numbers inside the
    joint limits. Rejects bools (a bool is an int subclass and almost
    certainly a wiring bug), strings, NaN/inf and out-of-limit angles.
    """
    try:
        items = list(values)
    except TypeError:
        raise ValueError(f"joint command must be a sequence, got {values!r}")
    if len(items) != 3:
        raise ValueError(
            f"joint command needs exactly 3 values {JOINT_NAMES}, "
            f"got {len(items)}")
    out = []
    for name, v in zip(JOINT_NAMES, items):
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise ValueError(f"{name} command must be a number, got {v!r}")
        v = float(v)
        if not math.isfinite(v):
            raise ValueError(f"{name} command must be finite, got {v!r}")
        if not Q_MIN <= v <= Q_MAX:
            raise ValueError(
                f"{name} command {v} rad outside limits [{Q_MIN}, {Q_MAX}]")
        out.append(v)
    return tuple(out)


def trajectory_point_cmd(joint_names, positions):
    """Map a JointTrajectory point (names + positions) to (q0, q1, q2).

    Names may arrive in any order but must be exactly motor0..2, once
    each; a partial or duplicated trajectory is rejected whole rather
    than half-applied to the arm.
    """
    names = list(joint_names)
    if sorted(names) != sorted(JOINT_NAMES):
        raise ValueError(
            f"trajectory joints must be exactly {JOINT_NAMES}, got {names}")
    by_name = dict(zip(names, positions))
    return validate_joint_cmd([by_name[n] for n in JOINT_NAMES])


def sanitize_label(text, *, allow_empty=True):
    """Validate a suction cube name / phase label for the gz StringMsg.

    The plugin logs phase into CSV and matches suction names against
    model names, so commas/newlines/control characters are rejected
    here instead of silently mangled downstream. Empty suction means
    release, hence allow_empty by default.
    """
    if not isinstance(text, str):
        raise ValueError(f"label must be str, got {text!r}")
    if not text and not allow_empty:
        raise ValueError("label must not be empty")
    if len(text) > MAX_NAME_LEN:
        raise ValueError(f"label longer than {MAX_NAME_LEN} chars")
    if any(ord(c) < 32 or ord(c) == 127 or c in ",\n\r" for c in text):
        raise ValueError(f"label contains control/CSV characters: {text!r}")
    return text


RATE_LIMIT_HZ = 20.0
STALE_TIMEOUT_S = 0.25


class RateWatchdog:
    """Pure 20 Hz rate limit + stale-command watchdog (#150).

    accept(now): True if a command may be forwarded now (at most
    RATE_LIMIT_HZ); records the accepted time. check_stale(now): True
    exactly once per stale episode when no command was accepted for
    STALE_TIMEOUT_S, so the node can issue one safe-stop hold.
    """

    def __init__(self, rate_hz=RATE_LIMIT_HZ, stale_s=STALE_TIMEOUT_S):
        self.min_interval = 1.0 / rate_hz
        self.stale_s = stale_s
        self.last_accepted = None
        self.stale_reported = False

    def accept(self, now):
        if (self.last_accepted is not None
                and now - self.last_accepted < self.min_interval):
            return False
        self.last_accepted = now
        self.stale_reported = False
        return True

    def check_stale(self, now):
        if self.last_accepted is None or self.stale_reported:
            return False
        if now - self.last_accepted >= self.stale_s:
            self.stale_reported = True
            return True
        return False
