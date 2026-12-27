"""delta_description package.xml + CMakeLists + offline xacro (delta-ros-ready-A r2).

Cross-file contract, stdlib only in CI (no colcon / ROS 2 / Gazebo claim):
package name == CMake project, ament_cmake buildtool == export build_type,
the xacro depend is justified by the xacro namespace/args actually used in
delta.urdf.xacro, and every DIRECTORY CMake installs exists in the package.
Expansion runs only where the real `xacro` package is importable (local venv
gate, Agent 3 2026-12-27 Cairo); in CI it skips explicitly.
"""
import os
import re
import unittest
import xml.etree.ElementTree as ET

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
PKG_DIR = os.path.join(ROOT, "ros2/delta_description")
XACRO_NS = "{http://www.ros.org/wiki/xacro}"

try:
    import xacro
except ImportError:  # CI: stdlib only
    xacro = None


def load():
    pkg = ET.parse(os.path.join(PKG_DIR, "package.xml")).getroot()
    cmake = open(os.path.join(PKG_DIR, "CMakeLists.txt")).read()
    src = ET.parse(os.path.join(PKG_DIR, "urdf/delta.urdf.xacro")).getroot()
    return pkg, cmake, src


def problems(pkg, cmake, src):
    p = []
    name = pkg.findtext("name")
    if pkg.get("format") != "3":
        p.append("format")
    if not re.fullmatch(r"\d+\.\d+\.\d+", pkg.findtext("version") or ""):
        p.append("version")
    if not (pkg.findtext("license") or "").strip():
        p.append("license")
    m = re.search(r"project\((\w+)\)", cmake)
    if not m or m.group(1) != name:
        p.append("project-name")
    if pkg.findtext("buildtool_depend") != "ament_cmake":
        p.append("buildtool")
    if pkg.find("export") is None or \
            pkg.find("export").findtext("build_type") != "ament_cmake":
        p.append("build-type")
    if "find_package(ament_cmake REQUIRED)" not in cmake:
        p.append("find-ament")
    if "ament_package()" not in cmake:
        p.append("ament-package")
    if not re.search(r"cmake_minimum_required\(VERSION 3\.\d+\)", cmake):
        p.append("cmake-min")
    deps = {d.text for d in pkg.findall("depend")}
    uses_xacro = any(e.tag.startswith(XACRO_NS) for e in src.iter())
    if uses_xacro != ("xacro" in deps):
        p.append("xacro-depend")
    if "robot_state_publisher" not in deps:
        p.append("rsp-depend")
    m = re.search(r"install\(DIRECTORY ([^)]+)\)", cmake, re.S)
    if not m:
        p.append("install")
    else:
        body = m.group(1)
        if "DESTINATION share/${PROJECT_NAME}" not in body:
            p.append("install-dest")
        dirs = body.split("DESTINATION")[0].split()
        if dirs != ["urdf/", "config/"]:
            p.append("install-dirs")
        for d in dirs:
            if not os.path.isdir(os.path.join(PKG_DIR, d)):
                p.append("missing-" + d)
    args = {a.get("name"): a.get("default")
            for a in src.findall(XACRO_NS + "arg")}
    if args != {"sim": "true",
                "hardware_plugin": "mock_components/GenericSystem"}:
        p.append("xacro-args")
    return p


class TestPackageCmakeXacro(unittest.TestCase):
    def test_cross_contract_clean(self):
        self.assertEqual(problems(*load()), [])

    def test_mutations_detected(self):
        pkg, cmake, src = load()
        self.assertIn("project-name",
                      problems(pkg, cmake.replace("delta_description",
                                                  "delta_desc"), src))
        self.assertIn("install-dirs",
                      problems(pkg, cmake.replace("config/", ""), src))
        pkg2, cmake2, src2 = load()
        for d in pkg2.findall("depend"):
            if d.text == "xacro":
                pkg2.remove(d)
        self.assertIn("xacro-depend", problems(pkg2, cmake2, src2))

    @unittest.skipIf(xacro is None, "xacro not installed (CI stdlib only)")
    def test_offline_expansion_both_modes(self):
        path = os.path.join(PKG_DIR, "urdf/delta.urdf.xacro")
        for sim, plugin in [("true", "gz_ros2_control/GazeboSimSystem"),
                            ("false", "mock_components/GenericSystem")]:
            doc = xacro.process_file(path, mappings={"sim": sim})
            root = ET.fromstring(doc.toprettyxml())
            self.assertEqual(root.get("name"), "delta")
            self.assertEqual(
                [e.text for e in root.iter("plugin")], [plugin])


if __name__ == "__main__":
    unittest.main(verbosity=2)
