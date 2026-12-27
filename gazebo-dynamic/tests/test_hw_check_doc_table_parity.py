"""hw_interface_check.py signals vs HARDWARE_INTERFACE.md table (#946).

Cross-file parity/divergence pin, AST/text only; the checker is never
imported or executed.
"""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts" / "hw_interface_check.py"
DOC = GD / "HARDWARE_INTERFACE.md"
EXPECTED_REQUIRED = {"/delta/joint_cmd", "/delta/suction", "/delta/phase",
                     "joint_position_feedback", "joint_torque_cmd"}
EXPECTED_TABLE_TOPICS = {"/delta/joint_cmd", "/delta/suction",
                         "/delta/phase",
                         "/model/conveyor/link/belt/track_cmd_vel"}


def script_constants():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    consts = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name) \
                and n.targets[0].id in ("EXPECTED", "PID",
                                        "REQUIRED_SIGNALS"):
            consts[n.targets[0].id] = ast.literal_eval(n.value)
    return consts


def table_rows(text):
    section = text.split("## 1.", 1)[1].split("## 2.", 1)[0]
    rows = []
    for line in section.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 5 and cells[0] not in ("الإشارة", "---"):
            rows.append(cells)
    return rows


class HwCheckDocParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.consts = script_constants()
        cls.doc = DOC.read_text(encoding="utf-8")
        cls.rows = table_rows(cls.doc)
        cls.topics = set()
        for cells in cls.rows:
            m = re.search(r"`(/[^`]+)`", cells[0])
            if m:
                cls.topics.add(m.group(1))

    def test_required_signals_and_table_topics(self):
        self.assertEqual(self.consts["REQUIRED_SIGNALS"],
                         EXPECTED_REQUIRED)
        self.assertEqual(len(self.rows), 7)
        self.assertEqual(self.topics, EXPECTED_TABLE_TOPICS)
        # Topic-named required signals are all in the doc table.
        self.assertTrue({s for s in EXPECTED_REQUIRED
                         if s.startswith("/")} <= self.topics)

    def test_divergence_arabic_rows_and_unrequired(self):
        # Divergence pinned: position/velocity/torque rows are named in
        # Arabic in the table, while the checker requires the English
        # joint_position_feedback / joint_torque_cmd identifiers; the
        # belt topic and velocity feedback are tabled but not required.
        labels = [cells[0] for cells in self.rows]
        self.assertIn("تغذية موضع المفاصل", labels)
        self.assertIn("تغذية سرعة المفاصل", labels)
        self.assertIn("أمر عزم المفاصل", labels)
        self.assertNotIn("/model/conveyor/link/belt/track_cmd_vel",
                         self.consts["REQUIRED_SIGNALS"])
        self.assertNotIn("joint_velocity_feedback",
                         self.consts["REQUIRED_SIGNALS"])

    def test_limits_agree_with_doc(self):
        self.assertEqual(self.consts["EXPECTED"], {"torque_cap_nm": 1.40})
        self.assertEqual(self.consts["PID"],
                         {"kp": 8.0, "kd": 0.55, "ki": 1.2,
                          "integral_clamp": 0.03})
        flat = re.sub(r"\s+", " ", self.doc)
        self.assertIn("سقف العزم 1.40 N·m", flat)
        self.assertIn("Kp=8", flat)
        self.assertIn("Kd=0.55", flat)
        self.assertIn("Ki=1.2", flat)


if __name__ == "__main__":
    unittest.main()
