"""Static contract Layers B/C for octave-pid-a/metrics_table.md (#412)."""
import json, re, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "octave-pid-a" / "metrics_table.md"
COMPARE = ROOT / "gazebo-dynamic" / "results" / "pid_compare.json"
LITERALS = [
    "script Octave-verified by Dash** in GNU Octave 8.4.0",
    "PR #196 comment 8097920542): exit 0",
    "PID rms 0.0250059 final 0.0080 | PD rms 0.0265816 final 0.0125",
    "Dash-regenerated PNGs checker PASS (3000x1875, 300 dpi), titles\nunclipped. Agent 3 did not run Octave.",
    "`graphs-A3/` are Python-rendered previews of the identical analytic",
    "Dash's Octave-regenerated PNG/CSV files were not attached",
    "so they are not committed here",
    "`octave --no-gui octave-pid-a/pid_pd_response.m`",
    "settling = last exit from 2%-of-step band",
    "(null = still outside at end); final error = err(end), not\nsteady-state error; saturation = % samples at 1.40 N*m cap.",
    "Layer B — pid_compare bench (DIFFERENT plant/scenario, do not mix)",
    "Instant step 0.24→0.44 rad, feedforward, payload mismatch",
    "(`results/pid_compare.{json,csv}`, PID.md layer 1, A1/Dash data):",
    "PID seed7 6/6 33.6 s; PD seed7 6/6 33.6 s; PID seed42 6/6 33.6 s;",
    "**PD seed42 missing** (interrupted by VM restart, not claimed).",
    "Raw logs lost in VM restart; numbers attributed to Dash's gate\nrecord, not re-measured here.",
    "flattened 3-joint timestamps made\ndt ~1/3 and understated torque integral ~3x",
    "true row dt + per-joint trapezoidal integral; regression test\nadded (10/10 pass). No measured torque claim until Dash re-runs\nlog mode on real logs.",
]
ROWS = {  # label: (json key, displayed values)
 "PD no payload": "PD_payload0.0", "PD 50 g": "PD_payload0.05",
 "PID no payload": "PID_payload0.0", "PID 50 g": "PID_payload0.05"}


def errors(text, bench):
    errs = [f"literal missing: {l}" for l in LITERALS if l not in text]
    for label, key in ROWS.items():
        m = re.search(rf"\| {re.escape(label)} \| ([\d.]+) \| ([\d.]+) \| "
                      rf"(-?[\d.]+) \| ([\d.]+) \| ([\d.]+)/([\d.]+) \|", text)
        if not m:
            errs.append(f"row missing: {label}"); continue
        got = [float(x) for x in m.groups()]; b = bench[key]
        want = [b["overshoot_pct"], b["settling_s"], b["ss_error_mrad"],
                b["rms_error_mrad"], b["peak_torque_nm"], b["rms_torque_nm"]]
        for g, w in zip(got, want):
            if abs(g - w) > 0.006:
                errs.append(f"{label}: {g} != {w}")
    if "pd seed42 6/6" in text.lower():
        errs.append("PD seed42 upgraded to claimed")
    return errs


class LayersBC(unittest.TestCase):
    def setUp(self):
        self.text = TABLE.read_text()
        self.bench = json.loads(COMPARE.read_text())["bench_step"]

    def test_contract(self):
        self.assertEqual(errors(self.text, self.bench), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace(
            "**PD seed42 missing**", "PD seed42 6/6"), self.bench))
        self.assertTrue(errors(self.text.replace(
            "Raw logs lost in VM restart; ", ""), self.bench))
        self.assertTrue(errors(self.text.replace(
            "| PD no payload | 0.00 |", "| PD no payload | 9.99 |"),
            self.bench))


if __name__ == "__main__":
    unittest.main()
