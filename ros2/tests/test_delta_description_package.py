"""delta_description package completeness (#283). Static, no colcon claim."""
import os, unittest, xml.etree.ElementTree as ET
ROOT=os.path.join(os.path.dirname(__file__),"..","delta_description")
def check(pkg_text,cmake_text):
    pkg=ET.fromstring(pkg_text)
    assert pkg.findtext("name")=="delta_description"
    assert pkg.find("export").findtext("build_type")=="ament_cmake"
    deps={d.text for d in pkg.findall("depend")}
    assert {"xacro","robot_state_publisher"}<=deps
    assert "install(DIRECTORY urdf/ config/" in cmake_text
    assert "share/${PROJECT_NAME}" in cmake_text
class TestDescription(unittest.TestCase):
    def test_package(self):
        check(open(os.path.join(ROOT,"package.xml")).read(),open(os.path.join(ROOT,"CMakeLists.txt")).read())
    def test_mutation_fails(self):
        pkg=open(os.path.join(ROOT,"package.xml")).read(); cmake=open(os.path.join(ROOT,"CMakeLists.txt")).read()
        with self.assertRaises(AssertionError): check(pkg.replace("delta_description","delta_desc"),cmake)
        with self.assertRaises(AssertionError): check(pkg,cmake.replace("config/",""))
if __name__=="__main__": unittest.main(verbosity=2)
