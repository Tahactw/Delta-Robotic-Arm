import os,re,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PKG=os.path.join(ROOT,"ros2/delta_description/package.xml")
CMAKE=os.path.join(ROOT,"ros2/delta_description/CMakeLists.txt")
def problems(pkg_text,cmake):
 p=[]; root=ET.fromstring(pkg_text)
 if root.findtext("name")!="delta_description": p.append("package name")
 if {d.text for d in root.findall("depend")}!={"xacro","robot_state_publisher"}: p.append("depends")
 if root.findtext("buildtool_depend")!="ament_cmake": p.append("buildtool")
 if "project(delta_description)" not in cmake: p.append("cmake project")
 m=re.search(r"install\(DIRECTORY ([^)]+?)\s+DESTINATION share/\$\{PROJECT_NAME\}\)",cmake,re.S)
 if not m or m.group(1).split()!=["urdf/","config/"]: p.append("install dirs")
 if "find_package(ament_cmake REQUIRED)" not in cmake: p.append("ament_cmake find")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PKG).read(),open(CMAKE).read()),[])
 def test_mutations(self):
  pkg,cmake=open(PKG).read(),open(CMAKE).read()
  self.assertTrue(problems(pkg.replace("<name>delta_description</name>","<name>delta_desc</name>"),cmake))
  self.assertTrue(problems(pkg,cmake.replace("urdf/ config/","urdf/")))
if __name__=="__main__": unittest.main()
