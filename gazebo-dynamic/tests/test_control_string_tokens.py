"""Static parity contract (#3343): scripts/control.py string-token
count/roots vs documented string-token anchors.

Pins exact tokenize STRING tokens (f-string FSTRING_* tokens excluded;
prefix = lowercased letters before opening quote, '' = none; quote =
opening quote sequence): total/distinct/singletons, prefix counts
(absent classes pinned zero), quote counts (absent classes pinned
zero), top repeated tokens (count>=2, count desc, token asc, max 10),
positions/roots in source order, and documented ``string-token``
anchors in Markdown under gazebo-dynamic/ (exact empty set; no
``string-token`` occurrence at all).
Stdlib only; target script is tokenized as text, never imported/executed.
"""
import io
import re
import tokenize
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"

EXPECTED_TOTAL = 60
EXPECTED_DISTINCT = 51
EXPECTED_SINGLETONS = 45
EXPECTED_PREFIXES = {'': 60, 'r': 0, 'b': 0, 'f': 0, 'u': 0, 'rb': 0, 'br': 0, 'rf': 0, 'fr': 0, 'ur': 0, 'ru': 0}
EXPECTED_QUOTES = {'"': 45, "'": 0, '"""': 15, "'''": 0}
EXPECTED_TOP_REPEATED = [('"max_abs_torque"', 3), ('"samples"', 3), ('"saturated"', 3), ('"dt"', 2), ('"max_closure_error"', 2), ('"max_tracking_error"', 2)]
EXPECTED_POSITIONS = [(1, 0), (45, 4), (62, 4), (73, 29), (94, 8), (140, 4), (149, 25), (154, 4), (183, 4), (199, 4), (215, 32), (216, 37), (227, 4), (236, 34), (237, 34), (238, 34), (239, 35), (241, 29), (247, 32), (248, 36), (249, 38), (250, 29), (252, 29), (275, 4), (284, 40), (286, 29), (290, 33), (291, 34), (304, 4), (319, 29), (343, 29), (354, 4), (366, 16), (366, 30), (366, 46), (367, 16), (367, 43), (368, 18), (370, 22), (371, 18), (371, 48), (373, 32), (374, 32), (379, 18), (380, 22), (380, 43), (388, 4), (408, 37), (409, 42), (411, 40), (412, 44), (414, 39), (417, 29), (418, 29), (425, 28), (426, 8), (438, 35), (445, 8), (447, 29), (449, 29)]
EXPECTED_ROOTS = ['"""Control upgrade for the Delta pick-and-place robot (issue #5, Agent 2).\n\nPure-stdlib building blocks, wired into the dynamic base on main\n(9589105, gazebo-dynamic/): ``PathSegment`` + ``DropPlanner`` are used by\n``scripts/main.py``; the feedforward / anti-windup / backlash maths here\nis mirrored in ``plugin/DeltaControl.cc`` (same constants), which also\nlogs per-phase torque, saturation, closure and tracking error.\n\n1. ``SCurveProfile`` / ``PathSegment`` -- jerk-limited (7-segment S-curve)\n   rest-to-rest motion with explicit (v, a, j) caps. Duration is *solved*\n   from the caps; a profile swap at fixed duration can raise peak velocity\n   and jerk (measured in CONTROL.md), so caps -- not duration -- are input.\n2. ``gravity_inertia_feedforward`` -- gravity + inertia feedforward torque\n   per upper arm from explicit masses/geometry, so PD feedback is not\n   doing all the work. Approximation, documented below; calibrate the\n   parameters against the integrated dynamic model, do not assume them.\n3. ``TorqueController`` -- PD + feedforward with the 1.40 N*m cap kept\n   exactly, conditional-integration anti-windup, and saturation logging.\n4. ``BacklashCompensator`` -- approach-direction bias of half the deadband.\n   The deadband itself is *not* removed or shrunk (no cheating physics).\n5. ``DropPlanner`` -- per-colour drop-point spread inside the box interior\n   plus a lower release height, so cubes do not stack at one offset point.\n6. ``ActuatorModel`` -- opt-in control realism (issue #56): command\n   delay, deadband, rate limit, first-order actuator lag and encoder\n   quantization between the commanded and applied joint angles, so\n   sim-to-real tuning is measured against a non-ideal actuator.\n   Off by default in main.py; validated seed path unchanged.\n7. ``PhaseLogger`` -- per-phase torque / saturation / closure-error /\n   tracking-error records and summary, for before/after comparison on\n   identical seeds. It only records numbers it is given; verified-sort\n   counts must still come from final cube poses in the simulator.\n\nTheta convention matches ``scripts/kinematics.py``: q = 0 is the upper\narm horizontal pointing radially out, positive q lowers the elbow, so\nthe gravity holding torque is ``-m*g*r*cos(q)`` (negative: gravity\nassists increasing q).\n"""', '"""Reject NaN/inf before it can poison controller state (#58).\n\n    A single NaN error used to saturate the torque output and leave\n    ``TorqueController.integral`` NaN forever, so every later good step\n    stayed saturated; NaN also slips past ``<= 0`` validation checks.\n    The plugin mirror (DeltaControl.cc) fails safe with zero torque\n    instead of raising, because it runs inside the physics step.\n    """', '"""Rest-to-rest scalar profile with |v|<=vmax, |a|<=amax, |j|<=jmax.\n\n    Handles all regimes: cruise at vmax (with or without reaching amax),\n    no cruise reaching amax, and short moves reaching neither.\n    ``sample(t)`` returns ``(s, v, a, j)``; jerk is piecewise constant and\n    bounded by jmax everywhere, including at segment joins (unlike cubic\n    smoothstep, whose jerk steps from -12*d/T**3 inside to 0 outside).\n    """', '"vmax/amax/jmax must be positive"', '"""Return (tj, ta, tv): jerk-phase, const-accel, cruise durations."""', '"""Baseline quintic move duration: max(0.35, 1.875*d/vmax).\n\n    The seed 7+42 gate at f2056e0 failed when S-curve caps solved\n    their own duration (long moves faster/higher peak acceleration,\n    short moves slower), shifting intercept and cycle timing until\n    cubes passed the pick window unpicked. main.py time-scales the\n    S-curve profile to this duration, restoring baseline timing.\n    """', '"vmax must be positive"', '"""Straight-line 3D move p0 -> p1 driven by an SCurveProfile.\n\n    Caps are on path speed / acceleration / jerk. ``at(t)`` returns\n    ``(pos, vel, acc)`` tuples, ready to feed IK + feedforward.\n    """', '"""Explicit masses/geometry. Defaults are the dynamic model values\n    in ``scripts/gen_world.py`` on main 9589105: upper arm 0.112 kg\n    (COM at mid-arm, inertia 8e-4), rods 0.019 kg each, platform\n    0.055 kg, cube 0.05 kg, L1 0.1299 m. They are inputs, not\n    assumptions baked into the maths."""', '"""Feedforward torque (N*m) per arm: gravity holding + inertia.\n\n    Model (approximation, stated plainly): upper arm as mass at its COM;\n    rods + effector + payload as an equivalent tip mass per arm\n    (2 rods + (effector+payload)/3) acting at L_UPPER. This ignores\n    forearm angle variation and loop-closure coupling, which the dynamic\n    plugin\'s measured closure error will expose; it removes the bulk\n    gravity/inertia load from PD, it does not replace feedback.\n    """', '"theta"', '"theta_ddot"', '"""One joint: tau = clamp(kp*e + kd*edot + ki*integral + tau_ff).\n\n    Anti-saturation: conditional integration -- the integrator freezes\n    while the output is saturated and the error would push it further\n    into saturation. The cap is a hard limit, never exceeded in output.\n    Saturation time is accumulated for per-phase reporting.\n    """', '"kp"', '"kd"', '"ki"', '"cap"', '"cap must be positive"', '"error"', '"error_dot"', '"feedforward"', '"dt"', '"dt must be positive"', '"""Command bias of half the deadband in the approach direction.\n\n    On a direction reversal the joint must traverse the deadband before\n    the load moves; biasing the command by deadband/2 in the new approach\n    direction centres the load in the deadband instead of leaving it at\n    one edge. The physical deadband width is unchanged.\n    """', '"deadband"', '"deadband must be >= 0"', '"target"', '"current"', '"""Grid of drop points inside a box interior, filled before stacking.\n\n    ``centre``/``interior`` are (x, y) box centre and inner size (m);\n    points keep a cube half-width plus ``margin`` from the walls. Index n\n    walks the grid; only after the grid is full does the release height\n    rise by one cube height per layer (no early high stack at one point,\n    the seed-7 failure mode). Release height is explicit and lower than\n    the current fixed 0.110 m drop in main.py if the caller passes so --\n    the caller owns confirming clearance against the real box height.\n    """', '"box interior too small for cube + margin"', '"index must be >= 0"', '"""Records measured samples only; summaries are computed from them."""', '"samples"', '"saturated"', '"max_abs_torque"', '"max_closure_error"', '"max_tracking_error"', '"samples"', '"saturated"', '"max_abs_torque"', '"max_abs_torque"', '"max_closure_error"', '"max_tracking_error"', '"saturation_fraction"', '"saturated"', '"samples"', '"""Non-ideal actuator between commanded and applied joint angles.\n\n    Models, in signal order: transport/command delay (buffered),\n    deadband (small command changes ignored, as with gear play /\n    driver dead zone), rate limit (max joint speed the drive can\n    follow), first-order lag (motor + current-loop bandwidth, time\n    constant ``tau_s``), and encoder quantization of the applied\n    angle. Commands are the 3-joint Delta vector; non-finite or\n    wrong-dimension inputs and parameters are rejected before any\n    state changes, and quantization never pushes a step past the\n    rate limit. Deterministic and pure-stdlib, so the same model\n    can run\n    in unit tests, in the Gazebo loop, and later against real\n    hardware logs. Defaults are mild (a healthy servo drive); the\n    point is measuring tracking degradation, not breaking control.\n    """', '"tau_s"', '"rate_limit_rad_s"', '"deadband_rad"', '"quantization_rad"', '"delay_s"', '"actuator parameters must be non-negative "', '"(rate limit positive)"', '"q_cmd"', '"""3 finite joint values, or ValueError; state untouched."""', '"q"', '"""Advance by ``dt`` seconds toward ``q_cmd``; return applied q."""', '"dt"', '"dt must be non-negative"']
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 60

PREFIX_CLASSES = ['', 'r', 'b', 'f', 'u', 'rb', 'br', 'rf', 'fr', 'ur', 'ru']
QUOTE_CLASSES = ['"', "'", '"""', "'''"]


def prefix_quote(s):
    i = 0
    while i < len(s) and s[i].isalpha():
        i += 1
    rest = s[i:]
    assert rest[:1] in ('"', chr(39)), s[:50]
    if rest.startswith('"""') or rest.startswith(chr(39) * 3):
        return s[:i].lower(), rest[:3]
    return s[:i].lower(), rest[:1]


def string_tokens():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    return [t for t in toks if t.type == tokenize.STRING]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"control string-token", text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"string-token", t, flags=re.IGNORECASE))
               for t in doc_texts())


def test_control_string_total_exact():
    assert len(string_tokens()) == EXPECTED_TOTAL


def test_control_string_distinct_exact():
    assert len(set(t.string for t in string_tokens())) == EXPECTED_DISTINCT


def test_control_string_singletons_exact():
    counts = Counter(t.string for t in string_tokens())
    assert sum(1 for v in counts.values() if v == 1) == EXPECTED_SINGLETONS


def test_control_string_prefixes_exact():
    counts = Counter(prefix_quote(t.string)[0] for t in string_tokens())
    assert {p: counts.get(p, 0) for p in PREFIX_CLASSES} == EXPECTED_PREFIXES
    assert set(counts) <= set(PREFIX_CLASSES)


def test_control_string_quotes_exact():
    counts = Counter(prefix_quote(t.string)[1] for t in string_tokens())
    assert {q: counts.get(q, 0) for q in QUOTE_CLASSES} == EXPECTED_QUOTES
    assert set(counts) <= set(QUOTE_CLASSES)


def test_control_string_top_repeated_exact():
    counts = Counter(t.string for t in string_tokens())
    top = sorted((kv for kv in counts.items() if kv[1] >= 2),
                 key=lambda kv: (-kv[1], kv[0]))[:10]
    assert top == EXPECTED_TOP_REPEATED


def test_control_string_positions_exact():
    assert [t.start for t in string_tokens()] == EXPECTED_POSITIONS


def test_control_string_roots_exact():
    assert [t.string for t in string_tokens()] == EXPECTED_ROOTS


def test_control_string_fstring_tokens_excluded():
    toks = tokenize.generate_tokens(io.StringIO(SCRIPT.read_text()).readline)
    fstring = [t for t in toks
               if tokenize.tok_name[t.type].startswith("FSTRING")]
    # STRING count is pinned separately; f-string parts never counted there.
    assert all(t.type != tokenize.STRING for t in fstring)


def test_control_doc_string_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(string_tokens()) - len(doc_anchors()) == EXPECTED_PARITY_GAP
