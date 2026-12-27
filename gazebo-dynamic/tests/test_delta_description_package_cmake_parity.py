import os,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PKG=os.path.join(ROOT,"ros2/delta_description/package.xml")
CMAKE=os.path.join(ROOT,"ros2/delta_description/CMakeLists.txt")
def problems(pkg_text,cmake_text):
 p=[]; root=ET.fromstring(pkg_text)
 name=root.findtext("name")
 if name!="delta_description": p.append("name")
 if f"project({name})" not in cmake_text: p.append("cmake project parity")
 if root.findtext("buildtool_depend")!="ament_cmake": p.append("buildtool")
 if root.find("export/build_type").text!="ament_cmake": p.append("build_type")
 if "find_package(ament_cmake REQUIRED)" not in cmake_text: p.append("find_package")
 if "ament_package()" not in cmake_text: p.append("ament_package")
 if "install(DIRECTORY urdf/ config/" not in cmake_text: p.append("install dirs")
 for rel in ("ros2/delta_description/urdf/delta.urdf.xacro","ros2/delta_description/config/controllers.yaml"):
  if not os.path.isfile(os.path.join(ROOT,rel)): p.append(rel)
 depends={e.text for e in root.findall("depend")}
 if not {"xacro","robot_state_publisher"}<=depends: p.append("depends")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PKG).read(),open(CMAKE).read()),[])
 def test_mutations(self):
  pkg,cmake=open(PKG).read(),open(CMAKE).read()
  self.assertTrue(problems(pkg.replace("<name>delta_description</name>","<name>other</name>"),cmake))
  self.assertTrue(problems(pkg,cmake.replace("ament_package()","")))
  self.assertTrue(problems(pkg.replace("<depend>xacro</depend>",""),cmake))
if __name__=="__main__": unittest.main()
