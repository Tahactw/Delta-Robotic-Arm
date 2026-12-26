"""Pure ROS2<->Gazebo bridge conversions for the Delta robot (#85).

No rclpy / gz imports here: every rule that can reject a bad command is
unit-testable with the stdlib alone, and bridge_node.py stays a thin
transport shell. Same fail-safe class as #58/#67: a non-finite or
out-of-limit joint command must never reach the plugin, where NaN
would poison the integrator.
"""
import math

JOINT_NAMES = ("motor0", "motor1", "motor2")
# Provenance (#163): reachable q range measured from
# gazebo-dynamic/scripts/kinematics.py ik() over the workspace box
# x,y in [-0.12, 0.12], z in [0.20, 0.40]: stated min -0.83 rad,
# max 1.84 rad. Correction 2026-12-26: that max is a coarse-grid
# (0.02 m) result (-0.827..1.841); finer sweeps of the same box reach
# qmax 1.982 (0.01 m) / 1.983 (0.005 m), qmin -0.828 -- so Q_MAX=1.9
# does NOT keep a margin outside the reachable range; it cuts into it.
# Values unchanged pending leader decision. PLACEHOLDER (mechanical): no hard-stop/datasheet source for
# [-0.9, 1.9] exists in repo; these are kinematic-workspace limits, not
# mechanical limits. Note SDF motor joints are narrower (-0.35..1.45,
# gen_world.py) -- bridge accepts commands the SDF joint cannot reach.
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


def joint_cmd_vector3d(values):
    """Map a joint command to gz Vector3d fields {'x': q0, 'y': q1, 'z': q2}.

    The plugin reads /delta/joint_cmd Vector3d as (q0, q1, q2) in x/y/z
    order (SPEC contract); validation runs first, so an invalid command
    raises instead of producing a partial message.
    """
    q0, q1, q2 = validate_joint_cmd(values)
    return {"x": q0, "y": q1, "z": q2}


def clamp_torque(tau):
    """Clamp one joint torque to the +-1.40 N*m output-shaft cap.

    Finite values saturate at the cap (matching the plugin hard cap and
    URDF effort limit); bool/str/NaN/inf raise ValueError -- a non-finite
    torque must never be silently clamped into a plausible command.
    """
    if isinstance(tau, bool) or not isinstance(tau, (int, float)):
        raise ValueError(f"torque must be a number, got {tau!r}")
    tau = float(tau)
    if not math.isfinite(tau):
        raise ValueError(f"torque must be finite, got {tau!r}")
    return max(-TORQUE_CAP_NM, min(TORQUE_CAP_NM, tau))


def suction_cmd(text):
    """ROS2 /delta/suction_cmd -> gz /delta/suction StringMsg data.

    Cube model name, or '' for release (empty allowed).
    """
    return sanitize_label(text, allow_empty=True)


def phase_cmd(text):
    """ROS2 /delta/phase_cmd -> gz /delta/phase StringMsg data.

    Phase labels are logged to CSV; empty is meaningless, so rejected.
    """
    return sanitize_label(text, allow_empty=False)
BELT_MIN, BELT_MAX = -1.0, 1.0  # TrackController min/max_velocity (gen_world.py)
BELT_GZ_TOPIC = "/model/conveyor/link/belt/track_cmd_vel"

def validate_belt_cmd(value):
    """Return belt velocity m/s in [-1, 1], or raise ValueError (#146)."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"belt command must be a number, got {value!r}")
    v = float(value)
    if not math.isfinite(v):
        raise ValueError(f"belt command must be finite, got {value!r}")
    if not BELT_MIN <= v <= BELT_MAX:
        raise ValueError(f"belt command {v} m/s outside [{BELT_MIN}, {BELT_MAX}]")
    return v
