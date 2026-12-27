"""Static contract: results/pid_pd/pid_vs_pd.md table/gains (#608)."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "gazebo-dynamic" / "results" / "pid_pd" / "pid_vs_pd.md"
TITLE = ("PID vs PD — ANALYTIC step 0.2 rad, disturbance 0.1 N*m, "
         "kp=8.0 kd=0.55 cap=1.4 — not Gazebo-measured")
HEADER = ["metric", "PID (ki=1.2)", "PD (ki=0)"]
ROWS = [
    ["error RMS (rad)", "0.025006", "0.026582"],
    ["error mean |e| (rad)", "0.013317", "0.01696"],
    ["error max |e| (rad)", "0.2", "0.2"],
    ["final error (rad)", "0.008", "0.0125"],
    ["settling time 2% (s)", "n/a", "n/a"],
    ["overshoot (%)", "0", "0"],
    ["torque RMS (N*m)", "0.10888", "0.10884"],
    ["torque peak (N*m)", "1.4", "1.4"],
    ["integral |tau| (N*m*s)", "0.30319", "0.3031"],
    ["saturation (% samples)", "0.033322", "0.033322"],
]


def parse_table(text):
    rows = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("|") and line.endswith("|"):
            # Metric names carry unescaped pipes, e.g. |e| and |tau|,
            # so anchor on the last two cells instead of splitting all.
            match = re.match(r"\| (.*) \| ([^|]*) \| ([^|]*) \|$", line)
            if not match:
                continue
            cells = [c.strip() for c in match.groups()]
            if all(set(c) <= {"-", " "} for c in cells):
                continue  # separator row
            rows.append(cells)
    return rows


def check(text):
    errors = []
    lines = [l for l in text.splitlines() if l.strip()]
    if not lines or lines[0] != TITLE:
        errors.append(f"title {lines[0] if lines else None!r}")
    for anchor in ["ANALYTIC", "not Gazebo-measured", "kp=8.0",
                   "kd=0.55", "cap=1.4"]:
        if anchor not in text:
            errors.append(f"anchor {anchor!r} missing")
    table = parse_table(text)
    if not table or table[0] != HEADER:
        errors.append(f"table header {table[0] if table else None}")
    if table[1:] != ROWS:
        errors.append(f"table rows {table[1:]}")
    return errors


class TestPidVsPdMdContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("ki=1.2", "ki=1.3")))
        self.assertTrue(check(self.text.replace("not Gazebo-measured",
                                                "Gazebo-measured")))
        self.assertTrue(check(self.text.replace("0.025006", "0.025007")))


if __name__ == "__main__":
    unittest.main()
