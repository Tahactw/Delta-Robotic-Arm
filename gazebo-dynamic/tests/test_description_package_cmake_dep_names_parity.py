import os,re,unittest,xml.etree.ElementTree as ET
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PKG=os.path.join(ROOT,"ros2/delta_description/package.xml")
CMAKE=os.path.join(ROOT,"ros2/delta_description/CMakeLists.txt")
def problems(pkg_text,cmake):
 p=[]; root=ET.fromstring(pkg_text)
 depends={d.text for d in root.findall("depend")}
 buildtool=root.findtext("buildtool_depend")
 if depends!={"xacro","robot_state_publisher"}: p.append("depends")
 if buildtool!="ament_cmake": p.append("buildtool")
 found=set(re.findall(r"find_package\((\w+)",cmake))
 if found!={"ament_cmake"}: p.append("find_package names")
 # Overlap is buildtool only; runtime dep names never appear in CMake.
 if found & depends: p.append("runtime dep in cmake")
 if found!={buildtool}: p.append("buildtool overlap")
 for dep in depends:
  if dep in cmake: p.append("dep named in cmake "+dep)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PKG).read(),open(CMAKE).read()),[])
 def test_mutations(self):
  pkg,cmake=open(PKG).read(),open(CMAKE).read()
  self.assertTrue(problems(pkg.replace("<depend>xacro</depend>","<depend>ament_cmake</depend>"),cmake))
  self.assertTrue(problems(pkg,cmake+"\nfind_package(xacro REQUIRED)\n"))
if __name__=="__main__": unittest.main()
