import csv, math, os, sys, tempfile, unittest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import spin_decay

HEADER = (["t", "suction", "saturated", "engaged", "serr",
           "rod_twist_max_deg", "cube_lat_mm"]
          + [f"spin{k}" for k in range(6)])


def write_log(path, spin0, tau=None):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HEADER)
        w.writeheader()
        for i, v in enumerate(spin0):
            row = {h: 0 for h in HEADER}
            row.update(t=i * 0.01, suction="cube_0", saturated=0,
                       engaged=1, serr=2.0, rod_twist_max_deg=10.0,
                       cube_lat_mm=3.0, spin0=v)
            w.writerow(row)


class SpinDecayTest(unittest.TestCase):
    def test_tau_recovery(self):
        # Synthetic free decay tau=0.10 s from 10 rad/s (#109 G).
        vals = [10.0 * math.exp(-i * 0.01 / 0.10) for i in range(200)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "log.csv")
            write_log(p, vals)
            r = spin_decay.analyze(p)
        self.assertEqual(r["rows"], 200)
        self.assertAlmostEqual(r["peak_spin"], 10.0, places=6)
        self.assertIsNotNone(r["tau_median"])
        self.assertAlmostEqual(r["tau_median"], 0.10, delta=0.01)
        self.assertEqual(r["serr_engaged_mm"]["mean"], 2000.0)

    def test_all_zero_spin_detected(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "log.csv")
            write_log(p, [0.0] * 50)
            r = spin_decay.analyze(p)
        self.assertEqual(r["peak_spin"], 0.0)
        self.assertEqual(r["rods"][0]["nonzero_frac"], 0.0)
        self.assertIsNone(r["tau_median"])


if __name__ == "__main__":
    unittest.main()
