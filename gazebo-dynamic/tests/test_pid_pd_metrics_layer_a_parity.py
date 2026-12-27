"""Layer A numeric parity: pid_pd_metrics.csv vs metrics_table.md (#810).

Text/CSV only; no target code imported or executed. Distinct from the
CSV-vs-JSON check (#760): this pins the human table to the CSV rows.
"""
import csv
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CSV_PATH = ROOT / "octave-pid-a" / "graphs-A3" / "pid_pd_metrics.csv"
TABLE = ROOT / "octave-pid-a" / "metrics_table.md"


def layer_a_rows(text):
    section = text.split("## Layer A", 1)[1].split("## Layer B", 1)[0]
    rows = {}
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 3 and cells[0] not in ("metric", "---"):
            rows[cells[0]] = (cells[1], cells[2])
    return rows


class LayerAParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with CSV_PATH.open(newline="", encoding="utf-8") as f:
            cls.csv = {r["metric"]: r for r in csv.DictReader(f)}
        cls.text = TABLE.read_text(encoding="utf-8")
        cls.rows = layer_a_rows(cls.text)

    def assert_parity(self, row_label, metric, tol=5e-6):
        pid_cell, pd_cell = self.rows[row_label]
        self.assertAlmostEqual(float(pid_cell),
                               float(self.csv[metric]["pid_ki1.2"]), delta=tol)
        self.assertAlmostEqual(float(pd_cell),
                               float(self.csv[metric]["pd_ki0"]), delta=tol)

    def test_error_rows_parity(self):
        self.assert_parity("error RMS (rad)", "error_rms_rad")
        self.assert_parity("error mean abs (rad)", "error_mean_abs_rad")
        self.assert_parity("final error (rad)", "error_final_rad", tol=5e-4)
        # Pinned headline values from the ticket.
        self.assertEqual(self.rows["error RMS (rad)"], ("0.025006", "0.026582"))
        self.assertEqual(self.rows["final error (rad)"], ("0.008", "0.0125"))

    def test_torque_integral_saturation_parity(self):
        pid, pd = self.rows["torque RMS / peak (N*m)"]
        for cell, col in ((pid, "pid_ki1.2"), (pd, "pd_ki0")):
            rms, peak = (float(x) for x in cell.split("/"))
            self.assertAlmostEqual(rms, float(self.csv["torque_rms_nm"][col]),
                                   delta=5e-6)
            self.assertAlmostEqual(peak, float(self.csv["torque_peak_nm"][col]),
                                   delta=1e-9)
        self.assert_parity("integral abs tau (N*m*s)",
                           "torque_integral_abs_nm_s")
        for cell, col in zip(self.rows["saturation %"],
                             ("pid_ki1.2", "pd_ki0")):
            value = float(re.match(r"[\d.]+", cell).group())
            self.assertAlmostEqual(
                value, float(self.csv["saturation_percent"][col]), delta=5e-5)

    def test_settling_null_and_overshoot_zero(self):
        self.assertEqual(self.csv["settling_time_s"]["pid_ki1.2"], "None")
        self.assertEqual(self.csv["settling_time_s"]["pd_ki0"], "None")
        self.assertIn("null", self.rows["settling 2% (s)"][0])
        self.assertIn("null", self.rows["settling 2% (s)"][1])
        self.assert_parity("overshoot %", "overshoot_percent", tol=0)

    def test_analytic_not_measured_labelling(self):
        flat = re.sub(r"\s+", " ", self.text)
        self.assertIn("labelled analytic — not measured", flat)
        self.assertIn("Layer A — analytic regenerated", flat)


if __name__ == "__main__":
    unittest.main()
