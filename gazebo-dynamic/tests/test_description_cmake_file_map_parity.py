import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CMAKE=os.path.join(ROOT,"ros2/delta_description/CMakeLists.txt")
MAP=os.path.join(ROOT,"gazebo-dynamic/FILE_MAP.md")
def problems(cmake,map_text):
 p=[]
 if "project(delta_description)" not in cmake: p.append("project")
 m=re.search(r"install\(DIRECTORY ([^)]+?)\s+DESTINATION share/\$\{PROJECT_NAME\}\)",cmake,re.S)
 if not m or m.group(1).split()!=["urdf/","config/"]: p.append("install dirs")
 # Exact divergence: FILE_MAP predates ROS2 stage, zero ros2 anchors.
 if re.search(r"ros2|delta_description",map_text,re.I): p.append("file_map ros2 anchor divergence")
 if "23 ملفًا" not in map_text: p.append("file_map file count anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CMAKE).read(),open(MAP).read()),[])
 def test_mutations(self):
  cmake,mp=open(CMAKE).read(),open(MAP).read()
  self.assertTrue(problems(cmake.replace("urdf/ config/","urdf/"),mp))
  self.assertTrue(problems(cmake,mp+"\nros2/delta_description\n"))
if __name__=="__main__": unittest.main()
