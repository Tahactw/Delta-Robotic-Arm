"""PID.md stated gains vs pid_vs_pd.json gains parity (#1012)."""
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"


def errors(pid_md, data):
    errs = []
    for pin in ("kp=8", "kd=0.55", "ki=1.2", "cap 1.40", "clamp ±0.03"):
        if pin not in pid_md:
            errs.append(f"PID.md pin missing: {pin}")
    note = data.get("note", "")
    for pin in ("kp=8.0", "kd=0.55", "cap=1.4", "not Gazebo-measured"):
        if pin not in note:
            errs.append(f"pid_vs_pd.json note pin missing: {pin}")
    # Divergence: json note omits ki/clamp; gains live only in PID.md there.
    if "ki=" in note or "clamp" in note:
        errs.append("json note gained ki/clamp; update divergence pin deliberately")
    for section in ("pid", "pd"):
        if data[section]["torque_peak_nm"] != 1.4:
            errs.append(f"{section} torque peak != cap 1.4")
        if data[section]["samples"] != 3001:
            errs.append(f"{section} samples != 3001")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.md = (GD / "PID.md").read_text()
        self.data = json.loads((GD / "results/pid_pd/pid_vs_pd.json").read_text())

    def test_pinned(self):
        self.assertEqual(errors(self.md, self.data), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.md.replace("ki=1.2", "ki=1.3"), self.data))
        bad = json.loads(json.dumps(self.data)); bad["note"] = bad["note"].replace("kp=8.0", "kp=9.0")
        self.assertTrue(errors(self.md, bad))


if __name__ == "__main__":
    unittest.main()
