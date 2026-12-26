#!/usr/bin/env python3
"""Unit tests for forearm_spin_audit.py (Issue #242).

Stdlib unittest on synthetic SDF fixtures only: _floats parsing
errors, audit_world (ball joint + damping present/absent) and
verdict_text branches. Analysis code only -- no dynamics/forearm
change and no spin claim.
"""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import forearm_spin_audit as audit  # noqa: E402

RODS = audit.EXPECTED_RODS


def make_sdf(joint_type="ball", damping=None, friction=None, rods=6,
             aligned=False, omit_joint_for=None, rod_parent=False,
             model_name="delta_robot"):
    links, joints = [], []
    for idx in range(rods):
        i, j = divmod(idx, 2)
        name = f"rod{i}_{j}"
        pose = ("0 0 0.15785 0 0 0" if aligned
                else "0 -0.084925 -0.133058 0 0 0")
        links.append(
            f'<link name="{name}"><inertial><pose>{pose}</pose>'
            "<mass>0.019</mass><inertia><ixx>0.00016</ixx>"
            "<iyy>0.00016</iyy><izz>1e-06</izz></inertia>"
            "</inertial></link>")
        if name == omit_joint_for:
            continue
        dyn = ""
        if damping is not None or friction is not None:
            inner = ""
            if damping is not None:
                inner += f"<damping>{damping}</damping>"
            if friction is not None:
                inner += f"<friction>{friction}</friction>"
            dyn = f"<axis><dynamics>{inner}</dynamics></axis>"
        joints.append(
            f'<joint name="ball_e{i}_{j}" type="{joint_type}">'
            f"<parent>upper{i}</parent><child>{name}</child>{dyn}</joint>")
    if rod_parent:
        joints.append(
            '<joint name="platform_link" type="fixed">'
            "<parent>rod0_0</parent><child>platform</child></joint>")
    return ('<?xml version="1.0"?><sdf version="1.9"><world name="w">'
            f'<model name="{model_name}">'
            + "".join(links + joints) + "</model></world></sdf>")


class FloatsTests(unittest.TestCase):
    def test_parses_exact_and_extra_values(self):
        self.assertEqual(audit._floats("1 2.5 -3", 3, "pose"),
                         [1.0, 2.5, -3.0])
        # Extra tokens beyond count are ignored.
        self.assertEqual(audit._floats("1 2 3 4", 2, "pose"), [1.0, 2.0])
        self.assertEqual(audit._floats("1e-06", 1, "izz"), [1e-06])

    def test_missing_text_raises(self):
        with self.assertRaisesRegex(audit.DataError, "missing pose"):
            audit._floats(None, 3, "pose")

    def test_too_few_numbers_raises(self):
        with self.assertRaisesRegex(audit.DataError, "expected 6 numbers"):
            audit._floats("0 0 0", 6, "inertial pose")
        with self.assertRaises(audit.DataError):
            audit._floats("", 1, "izz")

    def test_non_numeric_raises(self):
        with self.assertRaisesRegex(audit.DataError, "non-numeric"):
            audit._floats("0 x 0", 3, "pose")

    def test_non_finite_raises(self):
        for text in ("inf 0 0", "0 nan 0", "0 0 -inf"):
            with self.subTest(text=text):
                with self.assertRaisesRegex(audit.DataError, "non-finite"):
                    audit._floats(text, 3, "pose")


class AuditWorldTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, text, name="world.sdf"):
        path = self.dir / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_ball_joints_no_damping_clean(self):
        rods, problems = audit.audit_world(self.write(make_sdf()))
        self.assertEqual(problems, [])
        self.assertEqual([r.name for r in rods], RODS)
        for rod in rods:
            self.assertEqual(rod.elbow_joint_type, "ball")
            self.assertIsNone(rod.joint_damping)
            self.assertIsNone(rod.joint_friction)
            self.assertAlmostEqual(rod.rod_length_m, 0.3157, delta=1e-3)
            # Unaligned synthetic inertia: ratio flagged in findings.
            self.assertGreater(rod.axial_inertia_ratio, 2.0)
            self.assertTrue(rod.findings)

    def test_aligned_inertia_ratio_near_one(self):
        rods, problems = audit.audit_world(
            self.write(make_sdf(aligned=True)))
        self.assertEqual(problems, [])
        for rod in rods:
            self.assertAlmostEqual(rod.axial_inertia_ratio, 1.0, places=6)
            self.assertEqual(rod.findings, [])

    def test_declared_damping_flagged_for_reaudit(self):
        rods, problems = audit.audit_world(
            self.write(make_sdf(damping=0.01)))
        self.assertEqual(len(rods), 6)
        self.assertEqual(len(problems), 6)
        self.assertTrue(all("damping/friction declared" in p
                            for p in problems))
        self.assertTrue(all(r.joint_damping == 0.01 for r in rods))

    def test_declared_friction_flagged_for_reaudit(self):
        _, problems = audit.audit_world(
            self.write(make_sdf(friction=0.02)))
        self.assertEqual(len(problems), 6)

    def test_zero_damping_not_flagged(self):
        # Declared-but-zero damping exerts no torque; not a problem.
        rods, problems = audit.audit_world(
            self.write(make_sdf(damping=0.0)))
        self.assertEqual(problems, [])
        self.assertTrue(all(r.joint_damping == 0.0 for r in rods))

    def test_non_ball_joint_flagged(self):
        _, problems = audit.audit_world(
            self.write(make_sdf(joint_type="fixed")))
        self.assertEqual(len(problems), 6)
        self.assertTrue(all("expected 'ball'" in p for p in problems))

    def test_missing_rod_flagged(self):
        rods, problems = audit.audit_world(self.write(make_sdf(rods=5)))
        self.assertEqual(len(rods), 5)
        self.assertEqual(problems, ["missing rod link rod2_1"])

    def test_missing_elbow_joint_flagged(self):
        rods, problems = audit.audit_world(
            self.write(make_sdf(omit_joint_for="rod1_0")))
        self.assertEqual(len(rods), 6)
        self.assertEqual(problems, ["rod1_0: no elbow joint found"])

    def test_rod_parent_joint_flagged(self):
        _, problems = audit.audit_world(
            self.write(make_sdf(rod_parent=True)))
        self.assertEqual(len(problems), 1)
        self.assertIn("rod parent rod0_0", problems[0])

    def test_missing_file_and_bad_xml_and_no_model(self):
        with self.assertRaisesRegex(audit.DataError, "SDF not found"):
            audit.audit_world(self.dir / "nope.sdf")
        with self.assertRaisesRegex(audit.DataError, "unreadable XML"):
            audit.audit_world(self.write("<sdf><model>", "bad.sdf"))
        with self.assertRaisesRegex(audit.DataError, "no model named"):
            audit.audit_world(
                self.write(make_sdf(model_name="other"), "other.sdf"))


def rod(ratio):
    r = audit.RodAudit(name="rod0_0")
    r.axial_inertia_ratio = ratio
    return r


DAMPED = "axial socket-friction damping present: -socket_c*(w.u)*u"
LOGGED = "rod axial spin logged: spin0..spin5 columns present (#82 fix)"


class VerdictTextTests(unittest.TestCase):
    def test_fix_applied_branch(self):
        text = audit.verdict_text([rod(1.0)] * 6, [DAMPED, LOGGED])
        self.assertIn("axial spin fix applied (#82)", text)
        self.assertIn("physical measurement pending", text)

    def test_all_gaps_branch(self):
        text = audit.verdict_text([rod(50.0)], ["no axial spin damping"])
        self.assertIn("unconstrained and undamped", text)
        self.assertIn("no socket friction/damping", text)
        self.assertIn("inertia axes not rod-aligned", text)
        self.assertIn("spin rate not logged", text)

    def test_single_gap_branches(self):
        aligned = [rod(1.0)]
        text = audit.verdict_text(aligned, [LOGGED])
        self.assertIn("Fidelity gaps: no socket friction/damping.", text)
        text = audit.verdict_text([rod(3.0)], [DAMPED, LOGGED])
        self.assertIn("Fidelity gaps: inertia axes not rod-aligned.", text)
        text = audit.verdict_text(aligned, [DAMPED])
        self.assertIn("Fidelity gaps: spin rate not logged.", text)

    def test_empty_rods_not_aligned(self):
        # No rods audited can never read as the fix-applied branch.
        text = audit.verdict_text([], [DAMPED, LOGGED])
        self.assertIn("inertia axes not rod-aligned", text)
        self.assertNotIn("fix applied", text)

    def test_alignment_threshold(self):
        text = audit.verdict_text([rod(1.09)], [DAMPED, LOGGED])
        self.assertIn("fix applied", text)
        text = audit.verdict_text([rod(1.1)], [DAMPED, LOGGED])
        self.assertIn("inertia axes not rod-aligned", text)


if __name__ == "__main__":
    unittest.main()
