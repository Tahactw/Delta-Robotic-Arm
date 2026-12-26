"""Static AST contract pickplace/scripts/analyze_wobble.py (#478)."""
import ast, hashlib, re, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "pickplace" / "scripts" / "analyze_wobble.py"
EXPECTED_SIZE = 3656
EXPECTED_SHA256 = "dd1b281e64eaebb8ab02b58261871494ebc589e443d4a66a9de33fcea84f0836"
LITERALS = [
    "#!/usr/bin/env python3",
    "Measure cube wobble during suction carry from wobble_log.json",
    "Usage: analyze_wobble.py [wobble_log.json] [label]",
    "(on+0.7s .. off", "world +Z", "z-66mm", "0.25 s rolling mean",
    "angular speed from quaternion differences",
    "import json, math, sys", "import numpy as np",
    'path = sys.argv[1] if len(sys.argv) > 1 else "wobble_log.json"',
    "label = sys.argv[2] if len(sys.argv) > 2 else path",
    'd["pose_log"]', 'd["cmd_log"]', 'd["suction_log"]',
    "by_cube.setdefault(row[1], []).append(row)",
    "# cols: t x y z qx qy qz qw",
    "def cmd_at(t):", "i = np.searchsorted(cmd[:, 0], t)",
    "i = min(max(i, 1), len(cmd) - 1)",
    "a = 0 if t1 == t0 else (t - t0) / (t1 - t0)",
    "intervals.append((on[0], t, on[1])); on = None",
    "cup = cmd_at(t_on) + np.array([0, 0, -0.050])",
    "top = arr[i, 1:4] + np.array([0, 0, 0.016])",
    "m = (arr[:, 0] >= t_on + 0.7) & (arr[:, 0] <= t_off)",
    "if len(a) < 10:",
    'print(f"{best}: too few carry samples ({len(a)})"); continue',
    "tilt = np.degrees(np.arccos(np.clip("
    "1 - 2 * (q[:, 0]**2 + q[:, 1]**2), -1, 1)))",
    "np.array([0, 0, -0.066])", "err = a[:, 1:4] - target",
    "w = max(3, int(round(0.25 / dt)) | 1)", "ker = np.ones(w) / w",
    'mode="same"', "hp = hp[w:-w] if len(hp) > 2 * w else hp",
    "dq = np.abs(np.sum(q[1:] * q[:-1], axis=1))",
    "ang = 2 * np.arccos(np.clip(dq, -1, 1)) / np.diff(a[:, 0])",
    "* 1000)", 'print("MEAN over cubes: "',
]
KEYS = ["tilt_rms", "tilt_max", "err_rms_mm", "hp_rms_mm", "angvel_rms"]
UPGRADE = [r"verified", r"validated", r"confirmed", r"confirms",
           r"canonical", r"endorsed", r"approved", r"official",
           r"trusted", r"proven", r"proved", r"\bcorrect\b",
           r"accurate", r"production[- ]ready", r"\bmeasured\b",
           r"\bcurrent\b", "تم التحقق", "موثق", "مؤكد", "معتمد",
           "رسمي", "صحيحة", "صحيح", "أثبتت", "أثبت", "موثوقة", "موثوق",
           "المحاكاة أكدت", "مقاس", "الحالي", "المعتمد", "جاهز للإنتاج"]


def errors(text):
    errs = []
    raw = text.encode()
    if len(raw) != EXPECTED_SIZE:
        errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest() != EXPECTED_SHA256:
        errs.append("exact whole-source pin differs")
    for lit in LITERALS:
        if lit not in text:
            errs.append(f"missing: {lit}")
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        return errs + [f"parse: {e}"]
    imports = []
    for node in tree.body:
        if isinstance(node, ast.Import):
            imports += [(a.name, a.asname) for a in node.names]
    if imports != [("json", None), ("math", None), ("sys", None),
                   ("numpy", "np")]:
        errs.append(f"imports: {imports}")
    dict_keys = [[k.value for k in n.keys if isinstance(k, ast.Constant)]
                 for n in ast.walk(tree) if isinstance(n, ast.Dict)]
    if dict_keys.count(KEYS) != 2:
        errs.append("aggregate keys/order")
    for line in text.splitlines():
        low = line.lower()
        # Negation-safe: a negation elsewhere never exempts a claim.
        for pat in UPGRADE:
            if re.search(pat, low):
                errs.append(f"upgrade claim: {line.strip()}")
                break
    return errs


class AnalyzeWobble(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for old, new in [("t_on + 0.7", "t_on + 0.5"),
                         ("[0, 0, -0.050]", "[0, 0, -0.060]"),
                         ("[0, 0, 0.016]", "[0, 0, 0.020]"),
                         ("[0, 0, -0.066]", "[0, 0, -0.050]"),
                         ("len(a) < 10", "len(a) < 5"),
                         ("0.25 / dt", "0.5 / dt"),
                         ('agg = {"tilt_rms"', 'agg = {"tilt_mean"'),
                         ("import json, math, sys", "import json, sys"),
                         ("MEAN over cubes:", "AVERAGE:")]:
            self.assertTrue(errors(self.text.replace(old, new, 1)), old)
        for app in ["# This script is verified.\n",
                    "# Validated by simulation.\n",
                    "# Confirmed measured results.\n",
                    "# Canonical current version, endorsed.\n",
                    "# تم التحقق من هذا السكربت.\n",
                    "# النسخة المعتمدة الحالية.\n",
                    "# Approved official version.\n",
                    "# Trusted and proven.\n",
                    "# Simulation confirms the offsets.\n",
                    "# Simulation proved the offsets.\n",
                    "# Offsets are correct.\n",
                    "# Accurate results, production ready.\n",
                    "# Verified, not legacy.\n",
                    "# No longer legacy; verified.\n",
                    "# Not only current but canonical.\n",
                    "# هذا رسمي.\n",
                    "# الإزاحات صحيحة.\n",
                    "# أثبتت المحاكاة صحة السكربت.\n",
                    "# نتائج موثوقة.\n"]:
            self.assertTrue(errors(self.text + app), app)


if __name__ == "__main__":
    unittest.main()
