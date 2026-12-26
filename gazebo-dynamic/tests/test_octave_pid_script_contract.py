"""Static contract for octave-pid-a/pid_pd_response.m (#419).

Text parsing only: Octave is not run (Dash-only) and nothing is
imported or executed. The .m file itself is not edited here.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "octave-pid-a" / "pid_pd_response.m"

PARAMS = {
    "kp": "8.0",
    "kd": "0.55",
    "ki_pid": "1.2",
    "ki_pd": "0.0",
    "cap": "1.40",
    "iclamp": "0.03",
    "step": "0.2",
    "disturbance": "0.10",
    "dt": "0.001",
    "duration": "3.0",
}
LABELLING = ["ANALYTIC", "NOT Gazebo-measured"]
OUTPUTS = [
    "graphs-A3/{response,error,torque}.png",
    "pid_pd_metrics.csv",
    '"graphs-A3"',
    '"response.png"',
    '"error.png"',
    '"torque.png"',
]


def errors(text):
    errs = []
    for name, expected in PARAMS.items():
        match = re.search(
            rf"(?m)^{re.escape(name)}\s*=\s*([0-9.]+)\s*;", text)
        # Parameters share lines (e.g. "kp = 8.0; kd = 0.55;"), so also
        # accept an assignment following a semicolon on the same line.
        if match is None:
            match = re.search(
                rf";\s*{re.escape(name)}\s*=\s*([0-9.]+)\s*;", text)
        value = match.group(1) if match else None
        if value != expected:
            errs.append(f"{name} = {value!r} != {expected!r}")
    for literal in LABELLING + OUTPUTS:
        if literal not in text:
            errs.append(f"literal missing: {literal}")
    return errs


class OctavePidScriptContract(unittest.TestCase):
    def setUp(self):
        self.text = SCRIPT.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        # PID integral gain drift.
        self.assertTrue(errors(
            self.text.replace("ki_pid = 1.2", "ki_pid = 1.3", 1)))
        # Torque cap drift above the SPEC 1.40.
        self.assertTrue(errors(
            self.text.replace("cap = 1.40", "cap = 1.50", 1)))
        # NOT-measured labelling dropped.
        self.assertTrue(errors(
            self.text.replace("NOT Gazebo-measured", "Gazebo-measured", 1)))
        # Analytic labelling dropped.
        self.assertTrue(errors(
            self.text.replace("ANALYTIC", "MEASURED", 1)))
        # A documented output renamed.
        self.assertTrue(errors(
            self.text.replace('"torque.png"', '"torque2.png"', 1)))
        self.assertTrue(errors(
            self.text.replace("pid_pd_metrics.csv", "metrics.csv")))


if __name__ == "__main__":
    unittest.main()
