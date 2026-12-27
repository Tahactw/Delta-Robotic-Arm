import os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MARKER=os.path.join(ROOT,"ros2/delta_bridge/resource/delta_bridge")
SETUP=os.path.join(ROOT,"ros2/delta_bridge/setup.py")
def problems(marker_name,marker_text,setup_text):
 p=[]
 if marker_name!="delta_bridge": p.append("marker name")
 if marker_text!="": p.append("marker not empty")
 if 'name="delta_bridge"' not in setup_text: p.append("setup name")
 if '["resource/delta_bridge"]' not in setup_text: p.append("data_files marker")
 if '("share/ament_index/resource_index/packages",' not in setup_text: p.append("ament index dest")
 if '("share/delta_bridge", ["package.xml"])' not in setup_text: p.append("share dest")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(os.path.basename(MARKER),open(MARKER).read(),open(SETUP).read()),[])
 def test_mutations(self):
  setup=open(SETUP).read()
  self.assertTrue(problems("delta_bridge2","",setup))
  self.assertTrue(problems("delta_bridge","",setup.replace('name="delta_bridge"','name="bridge"')))
if __name__=="__main__": unittest.main()
