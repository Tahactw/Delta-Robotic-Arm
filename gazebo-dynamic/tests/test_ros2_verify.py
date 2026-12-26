"""Mutation tests for scripts/ros2_verify.py (Issue #230). Stdlib only.

Builds a minimal temp root satisfying check() from the script's own
REQUIRED/EXPECTED_* constants, then mutates one contract at a time.
No ROS2 runtime claim: static text inspection only.
"""
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = os.path.join(os.path.dirname(__file__), "..")
spec = importlib.util.spec_from_file_location(
    "ros2_verify", os.path.join(ROOT, "scripts", "ros2_verify.py"))
rv = importlib.util.module_from_spec(spec)
sys.modules["ros2_verify"] = rv
spec.loader.exec_module(rv)


def build_root(base: Path) -> Path:
    files = {
        rv.REQUIRED[0]: "\n".join(
            f'node_.Subscribe("{t}", cb);'
            for t in sorted(rv.EXPECTED_SUBSCRIBE)),
        rv.REQUIRED[1]: "from gz.transport13 import Node\n" + "\n".join(
            f"pub = node.advertise('{t}', Msg)"
            for t in sorted(rv.EXPECTED_PUBLISH)),
        rv.REQUIRED[2]: json.dumps({"signals": [
            {"name": t} for t in sorted(rv.EXPECTED_PUBLISH)]}),
        rv.REQUIRED[3]: "#!/bin/bash\npython3 scripts/main.py\n",
        rv.REQUIRED[4]: ('<sdf version="1.10"><world name="w">'
                         '<plugin filename="gz-sim-physics-system"/>'
                         "</world></sdf>"),
    }
    for rel, text in files.items():
        dest = base / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text)
    return base


class TestRos2Verify(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = build_root(Path(self.tmp.name) / "base")

    def mutated(self, rel, old, new):
        work = Path(self.tmp.name) / f"mut{len(list(Path(self.tmp.name).iterdir()))}"
        shutil.copytree(self.base, work)
        target = work / rel
        text = target.read_text()
        self.assertIn(old, text)
        target.write_text(text.replace(old, new, 1))
        return rv.check(work)[0]

    def test_minimal_root_passes(self):
        errors, warnings = rv.check(self.base)
        self.assertEqual(errors, [])
        self.assertTrue(any(w.startswith("GAP:") for w in warnings))

    def test_missing_file_reported(self):
        work = Path(self.tmp.name) / "missing"
        shutil.copytree(self.base, work)
        (work / rv.REQUIRED[2]).unlink()
        errors, _ = rv.check(work)
        self.assertTrue(any("missing required file" in e
                            and rv.REQUIRED[2] in e for e in errors), errors)

    def test_plugin_topic_drift_reported(self):
        errors = self.mutated(rv.REQUIRED[0],
                              '"/delta/joint_cmd"', '"/deltaX/joint_cmd"')
        self.assertTrue(any("plugin subscriptions" in e for e in errors),
                        errors)

    def test_main_publish_drift_reported(self):
        errors = self.mutated(rv.REQUIRED[1],
                              "'/delta/suction'", "'/deltaX/suction'")
        self.assertTrue(any("main.py publishes" in e for e in errors),
                        errors)

    def test_contract_topic_drift_reported(self):
        errors = self.mutated(rv.REQUIRED[2],
                              '"/delta/phase"', '"/deltaX/phase"')
        self.assertTrue(any("hardware_interface.json topics" in e
                            for e in errors), errors)

    def test_transport_change_reported(self):
        errors = self.mutated(rv.REQUIRED[1],
                              "from gz.transport13 import Node",
                              "from gz.transport14 import Node")
        self.assertTrue(any("gz.transport13" in e for e in errors), errors)

    def test_no_system_plugins_reported(self):
        errors = self.mutated(rv.REQUIRED[4],
                              'filename="gz-sim-physics-system"',
                              'filename="custom-system"')
        self.assertTrue(any("no gz-sim system plugins" in e
                            for e in errors), errors)


if __name__ == "__main__":
    unittest.main()
