"""Static contract: PID.md Layer-1/tuning vs pid_compare.json (#343)."""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic" / "PID.md"
DATA = ROOT / "gazebo-dynamic" / "results" / "pid_compare.json"

CASES = {
    "PD, no payload": "PD_payload0.0",
    "PD, 50 g": "PD_payload0.05",
    "PID, no payload": "PID_payload0.0",
    "PID, 50 g": "PID_payload0.05",
}
FIELDS = ["overshoot_pct", "settling_s", "ss_error_mrad", "rms_error_mrad",
          "peak_torque_nm", "rms_torque_nm", "saturation_pct"]


def check(doc, data):
    errors = []
    gains = data["gains"]
    for pat, val in [(r"kp=([\d.]+)", gains["kp"]), (r"kd=([\d.]+)", gains["kd"]),
                     (r"ki=([\d.]+)", gains["ki_pid"]),
                     (r"cap ([\d.]+) N", gains["cap_nm"])]:
        m = re.search(pat, doc)
        if not m or float(m.group(1)) != val:
            errors.append(f"tuning {pat} != {val}")
    if "±0.03" not in doc:
        errors.append("integral clamp ±0.03 missing")
    for label, key in CASES.items():
        line = next((ln for ln in doc.splitlines()
                     if ln.startswith("| " + label + " |")), None)
        if line is None:
            errors.append(f"row {label} missing")
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")][1:]
        if len(cells) != len(FIELDS):
            errors.append(f"row {label} has {len(cells)} cells")
            continue
        for cell, field in zip(cells, FIELDS):
            want = data["bench_step"][key][field]
            dec = len(cell.replace("−", "-").split(".")[1]) if "." in cell else 0
            if round(want, dec) != float(cell.replace("−", "-")):
                errors.append(f"{label} {field}: doc {cell} != json {want}")
    sweep = data["ki_sweep_payload"]
    for pat, field in [(r"overshoot ([\d. /]+) %", "overshoot_pct"),
                       (r"settling ([\d. /]+) s", "settling_s")]:
        m = re.search(pat, doc)
        if not m:
            errors.append(f"sweep {field} missing")
            continue
        vals = [float(x) for x in m.group(1).split("/")]
        want = [round(s[field], 2 if field == "overshoot_pct" else 3) for s in sweep]
        if vals != want:
            errors.append(f"sweep {field}: {vals} != {want}")
    return errors


class TestPidDocContract(unittest.TestCase):
    def setUp(self):
        self.doc = DOC.read_text()
        self.data = json.loads(DATA.read_text())

    def test_contract(self):
        self.assertEqual(check(self.doc, self.data), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.doc.replace("22.46", "22.47", 1), self.data))
        self.assertTrue(check(self.doc.replace(
            "1.20 / 1.41", "1.41 / 1.20", 1), self.data))
        self.assertTrue(check(self.doc.replace("ki=1.2", "ki=1.3", 1), self.data))


if __name__ == "__main__":
    unittest.main()
