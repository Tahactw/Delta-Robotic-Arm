"""Static AST contract: bridge_node.py topic/type anchors (#564). No exec."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "delta_bridge" / "delta_bridge" / "bridge_node.py"
TOPICS = {"/delta/joint_cmd", "/delta/suction", "/delta/phase", "/delta/estop",
          "/delta/suction_cmd", "/delta/phase_cmd", "/delta/trajectory",
          "/delta/belt_cmd_vel"}
IMPORTS = {"rclpy", "rclpy.node", "std_msgs.msg", "trajectory_msgs.msg",
           "gz.msgs10.boolean_pb2", "gz.msgs10.double_pb2",
           "gz.msgs10.stringmsg_pb2", "gz.msgs10.vector3d_pb2",
           "gz.transport13"}
GUARDS = ["validate_joint_cmd", "trajectory_point_cmd", "suction_cmd",
          "phase_cmd", "validate_belt_cmd", "joint_cmd_vector3d"]


def check(text):
    errors, tree = [], ast.parse(text)
    funcs = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    if funcs != ["main"]:
        errors.append(f"module functions {funcs}")
    classes = [n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)]
    if classes != ["DeltaBridge"]:
        errors.append(f"classes {classes}")
    strings = {n.value for n in ast.walk(tree)
               if isinstance(n, ast.Constant) and isinstance(n.value, str)}
    missing = TOPICS - strings
    if missing:
        errors.append(f"topics missing {sorted(missing)}")
    imports = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            imports |= {a.name for a in n.names}
        elif isinstance(n, ast.ImportFrom) and n.module:
            imports.add(n.module)
    if not IMPORTS <= imports:
        errors.append(f"imports missing {sorted(IMPORTS - imports)}")
    calls = {n.func.id for n in ast.walk(tree) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Name)}
    for guard in GUARDS:
        if guard not in calls:
            errors.append(f"guard call {guard} missing")
    if text.count("except ValueError") < 5:
        errors.append("drop-on-ValueError handlers missing")
    if '__name__=="__main__"' not in text.replace(" ", ""):
        errors.append("__main__ guard missing")
    return errors


class TestBridgeNodeAstContract(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace('"/delta/estop"', '"/delta/stop"')))
        self.assertTrue(check(self.text.replace("validate_belt_cmd(msg.data)",
                                                "msg.data")))


if __name__ == "__main__":
    unittest.main()
