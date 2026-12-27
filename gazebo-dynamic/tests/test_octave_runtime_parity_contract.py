"""Static contract: octave runtime vs metrics_table parity (#763)."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "octave-pid-b" / "06-octave-runtime-A15.md"
TAB = ROOT / "octave-pid-a" / "metrics_table.md"


def check(run, tab):
    errors = []
    for name, text, anchors in [
        ("runtime", run, ["GNU Octave, version 8.4.0", "/usr/bin/octave",
                          "octave --no-gui octave-pid-b/octave_response_A16.m",
                          "not-measured", "No invented numbers"]),
        ("metrics_table", tab, ["GNU Octave 8.4.0",
                                "octave --no-gui octave-pid-a/pid_pd_response.m",
                                "Layer A — analytic",
                                "labelled analytic — not measured",
                                "Layer C — measured Gazebo"]),
    ]:
        for anchor in anchors:
            if anchor not in text:
                errors.append(f"{name} anchor {anchor!r} missing")
    if "8.4.0" not in run or "8.4.0" not in tab:
        errors.append("Octave version parity")
    return errors


class TestOctaveRuntimeParityContract(unittest.TestCase):
    def setUp(self):
        self.run = RUN.read_text()
        self.tab = TAB.read_text()

    def test_contract(self):
        self.assertEqual(check(self.run, self.tab), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.run.replace("8.4.0", "8.5.0"), self.tab))
        self.assertTrue(check(self.run,
                              self.tab.replace("not measured", "measured")))


if __name__ == "__main__":
    unittest.main()
