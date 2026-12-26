"""Static contract: PID.md Layer-1 bench table/ki-sweep vs pid_compare.json (#343).

Stdlib text/JSON parsing only. Layer-2 seed-gate claims in PID.md are
physical evidence and explicitly out of scope for this static test.
"""
import json
import re
import unittest
from pathlib import Path

GAZEBO = Path(__file__).resolve().parents[1]
DOC = GAZEBO / "PID.md"
DATA = GAZEBO / "results" / "pid_compare.json"

CASES = {
    "PD, no payload": "PD_payload0.0",
    "PD, 50 g": "PD_payload0.05",
    "PID, no payload": "PID_payload0.0",
    "PID, 50 g": "PID_payload0.05",
}
FIELDS = ["overshoot_pct", "settling_s", "ss_error_mrad", "rms_error_mrad",
          "peak_torque_nm", "rms_torque_nm", "saturation_pct"]


def fmt(value, cell):
    decimals = len(cell.split(".")[1]) if "." in cell else 0
    return f"{value:.{decimals}f}"


def errors(doc, data):
    errs = []
    gains = data.get("gains", {})
    tuning = {"kp": gains.get("kp"), "kd": gains.get("kd"),
              "ki": gains.get("ki_pid")}
    if tuning != {"kp": 8.0, "kd": 0.55, "ki": 1.2}:
        errs.append(f"pid_compare.json gains drifted: {tuning}")
    for name, value in tuning.items():
        if f"{name}={value:g}" not in doc:
            errs.append(f"PID.md tuning line missing {name}={value:g}")
    if gains.get("ki_pd") != 0.0 or "`ki=0`" not in doc:
        errs.append("PD ki=0 not pinned in JSON/PID.md")
    if "integral clamp ±0.03" not in doc:
        errs.append("PID.md integral clamp ±0.03 missing")
    cap = gains.get("cap_nm")
    if cap != 1.4 or f"cap {cap:.2f} N·m" not in doc:
        errs.append("torque cap mismatch JSON/PID.md")

    rows = {}
    for line in doc.splitlines():
        if line.startswith("|"):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) == 8 and cells[0] in CASES:
                rows[cells[0]] = cells[1:]
    if set(rows) != set(CASES):
        errs.append(f"Layer-1 table cases {sorted(rows)} != {sorted(CASES)}")
    bench = data.get("bench_step", {})
    for case, key in CASES.items():
        if case not in rows:
            continue
        record = bench.get(key, {})
        for cell, field in zip(rows[case], FIELDS):
            cell = cell.replace("−", "-")
            if field not in record or fmt(record[field], cell) != cell:
                errs.append(
                    f"{case} {field}: table {cell} != JSON {record.get(field)}")

    flat = re.sub(r"\s+", " ", doc)
    sweep = data.get("ki_sweep_payload", [])
    ki_seq = " / ".join(f"{r['ki']:g}" for r in sweep)
    if f"ki {ki_seq} →" not in flat:
        errs.append("ki-sweep ki sequence mismatch")
    for label, field, unit in (("overshoot", "overshoot_pct", "%"),
                               ("2% settling", "settling_s", "s")):
        match = re.search(rf"{re.escape(label)} ([\d. /]+) {re.escape(unit)}",
                          flat)
        if not match:
            errs.append(f"ki-sweep {label} sequence not found")
            continue
        cells = [c.strip() for c in match.group(1).split("/")]
        if len(cells) != len(sweep):
            errs.append(f"ki-sweep {label} length {len(cells)} != {len(sweep)}")
            continue
        for cell, record in zip(cells, sweep):
            if fmt(record[field], cell) != cell:
                errs.append(
                    f"ki-sweep {label} ki={record['ki']:g}: "
                    f"doc {cell} != JSON {record[field]}")
    return errs


class PidDocContract(unittest.TestCase):
    def setUp(self):
        self.doc = DOC.read_text()
        self.data = json.loads(DATA.read_text())

    def test_pid_doc_contract(self):
        self.assertEqual(errors(self.doc, self.data), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.doc.replace("22.46", "22.47", 1),
                               self.data))
        self.assertTrue(errors(
            self.doc.replace("overshoot 1.20 / 1.41", "overshoot 1.41 / 1.20"),
            self.data))
        self.assertTrue(errors(self.doc.replace("ki=1.2", "ki=1.3", 1),
                               self.data))


if __name__ == "__main__":
    unittest.main()
