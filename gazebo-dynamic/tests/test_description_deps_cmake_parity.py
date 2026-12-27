import os,re,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PKG=os.path.join(ROOT,"ros2/delta_description/package.xml")
CMAKE=os.path.join(ROOT,"ros2/delta_description/CMakeLists.txt")
def problems(pkg_text,cmake):
 p=[]; root=ET.fromstring(pkg_text)
 if root.findtext("name")!="delta_description": p.append("name")
 depends={d.text for d in root.findall("depend")}
 if depends!={"xacro","robot_state_publisher"}: p.append("depends")
 if root.findtext("buildtool_depend")!="ament_cmake": p.append("buildtool")
 found=set(re.findall(r"find_package\((\w+)",cmake))
 if found!={"ament_cmake"}: p.append("find_package set")
 # Divergence: runtime depends are declared, never find_package'd.
 if depends & found: p.append("dep divergence changed")
 if "project(delta_description)" not in cmake: p.append("project")
 if "install(DIRECTORY urdf/ config/" not in cmake: p.append("install dirs")
 if "DESTINATION share/${PROJECT_NAME})" not in cmake: p.append("install dest")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PKG).read(),open(CMAKE).read()),[])
 def test_mutations(self):
  pkg,cmake=open(PKG).read(),open(CMAKE).read()
  self.assertTrue(problems(pkg.replace("<depend>xacro</depend>","<depend>urdf</depend>"),cmake))
  self.assertTrue(problems(pkg,cmake.replace("find_package(ament_cmake REQUIRED)","find_package(ament_cmake REQUIRED)\nfind_package(xacro REQUIRED)")))
if __name__=="__main__": unittest.main()
