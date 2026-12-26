"""Static contract for ros2/launch/delta_control.launch.py (#265).

Stdlib AST/text only, no ROS2 import: referenced config/urdf paths
exist, spawner controller names match controllers.yaml, and
package/executable pairs are the documented ones. No launch claim.
"""
import ast
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
ROS2 = os.path.join(ROOT, "gazebo-dynamic", "ros2")
LAUNCH = os.path.join(ROS2, "launch", "delta_control.launch.py")
CONTROLLERS = os.path.join(ROS2, "config", "controllers.yaml")


def launch_facts():
    with open(LAUNCH) as f:
        tree = ast.parse(f.read())
    nodes, joins, share_pkgs = [], [], []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        name = func.id if isinstance(func, ast.Name) else getattr(
            func, "attr", None)
        kwargs = {kw.arg: kw.value for kw in node.keywords}
        if name == "Node":
            entry = {}
            for key in ("package", "executable"):
                val = kwargs.get(key)
                entry[key] = val.value if isinstance(
                    val, ast.Constant) else None
            args = kwargs.get("arguments")
            entry["arguments"] = [
                e.value for e in args.elts
                if isinstance(e, ast.Constant)] if isinstance(
                    args, ast.List) else []
            nodes.append(entry)
        elif name == "join":
            joins.append([a.value for a in node.args
                          if isinstance(a, ast.Constant)])
        elif name == "get_package_share_directory" and node.args:
            if isinstance(node.args[0], ast.Constant):
                share_pkgs.append(node.args[0].value)
    return nodes, joins, share_pkgs


def yaml_controller_names():
    with open(CONTROLLERS) as f:
        text = f.read()
    # Controller blocks: 4-space indented keys with a type: child.
    return set(re.findall(r"^    (\w+):\n      type:", text, re.M))


class TestDeltaControlLaunch(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.nodes, cls.joins, cls.share_pkgs = launch_facts()

    def test_referenced_paths_exist(self):
        rels = {os.path.join(*parts) for parts in self.joins if parts}
        self.assertIn(os.path.join("urdf", "delta.urdf.xacro"), rels)
        self.assertIn(os.path.join("config", "controllers.yaml"), rels)
        for rel in rels:
            self.assertTrue(os.path.exists(os.path.join(ROS2, rel)), rel)

    def test_spawner_names_match_controllers_yaml(self):
        spawned = {a for n in self.nodes if n["executable"] == "spawner"
                   for a in n["arguments"]}
        self.assertEqual(spawned, yaml_controller_names())
        self.assertEqual(
            spawned, {"joint_state_broadcaster",
                      "delta_trajectory_controller"})

    def test_package_executable_pairs(self):
        pairs = {(n["package"], n["executable"]) for n in self.nodes}
        self.assertEqual(pairs, {
            ("controller_manager", "ros2_control_node"),
            ("controller_manager", "spawner"),
            ("robot_state_publisher", "robot_state_publisher"),
        })
        self.assertEqual(self.share_pkgs, ["delta_ros2_control"])


if __name__ == "__main__":
    unittest.main()
