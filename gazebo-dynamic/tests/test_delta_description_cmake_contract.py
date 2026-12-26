"""Static contract: delta_description CMakeLists.txt (#561). Text only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "ros2" / "delta_description" / "CMakeLists.txt"


def check(text):
    errors = []
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines or lines[0] != "cmake_minimum_required(VERSION 3.8)":
        errors.append("cmake_minimum_required(VERSION 3.8) not first")
    if "project(delta_description)" not in lines:
        errors.append("project(delta_description) missing")
    if "find_package(ament_cmake REQUIRED)" not in lines:
        errors.append("ament_cmake find_package missing")
    m = re.search(r"install\(DIRECTORY\s+([^)]*)\)", text, re.S)
    if not m:
        errors.append("install(DIRECTORY ...) missing")
    else:
        body = " ".join(m.group(1).split())
        if body != "urdf/ config/ DESTINATION share/${PROJECT_NAME}":
            errors.append(f"install body {body!r}")
    if not lines or lines[-1] != "ament_package()":
        errors.append("ament_package() not last")
    order = [text.find(s) for s in ["cmake_minimum_required", "project(",
                                    "find_package", "install(", "ament_package()"]]
    if order != sorted(order) or -1 in order:
        errors.append("cmake statement order drift")
    return errors


class TestDeltaDescriptionCmakeContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace("urdf/ config/", "urdf/")))
        self.assertTrue(check(self.text.replace("ament_package()", "")))


if __name__ == "__main__":
    unittest.main()
