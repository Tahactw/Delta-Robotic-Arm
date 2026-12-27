"""Exact static contract for results/control_log_seed42.csv (#644).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. Static text only, no simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "results" / "control_log_seed42.csv"


class TestControlLogSeed42CsvExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.lines = cls.data.decode("utf-8").splitlines()

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 353674)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "8b24f7ec1a3cfac7024096b1c7068c2a7dc1d4a234a88cde2e8d0c32e38ac697")

    def test_header_lines_first_last(self):
        self.assertEqual(len(self.lines), 3153)
        self.assertEqual(
            self.lines[0],
            "t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm")
        self.assertEqual(
            self.lines[1],
            "0.001,0.103656,0.103656,0.103656,-0.29839,-0.29839,"
            "-0.29839,0,0,0.3539,0,-1,1.38778e-14")
        self.assertEqual(
            self.lines[-1],
            "33.648,0.0788494,0.0797419,0.0839967,-0.143962,-0.135053,"
            "-0.137976,-0.000539181,0.000424501,0.343097,0,-1,0.0462447")


if __name__ == "__main__":
    unittest.main()
