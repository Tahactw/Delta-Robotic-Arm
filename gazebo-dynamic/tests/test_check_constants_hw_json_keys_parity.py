import ast,json,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY_PATH=os.path.join(ROOT,"ros2/check_constants.py")
JSON_PATH=os.path.join(ROOT,"gazebo-dynamic/hardware_interface.json")
def problems(py_text,data):
 p=[]; vals={}
 for n in ast.parse(py_text).body:
  if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name):
   try: vals[n.targets[0].id]=ast.literal_eval(n.value)
   except Exception: pass
 if vals.get("EXPECTED_MM")!={"Rb":74.65,"Rp":34.7,"L1":129.9,"L2":315.7}: p.append("EXPECTED_MM")
 if vals.get("EXPECTED_CAP")!=1.40: p.append("EXPECTED_CAP")
 if vals.get("JOINTS")!=["motor0","motor1","motor2"]: p.append("JOINTS")
 if list(data)!=["contract","version","source_of_truth","signals","limits","safety","log_columns","sim_real_boundary"]: p.append("json top keys")
 if data.get("limits",{}).get("torque_cap_nm")!=vals.get("EXPECTED_CAP"): p.append("cap parity")
 # Divergence: geometry keys Rb/Rp/L1/L2 are not JSON key names.
 if set(vals.get("EXPECTED_MM",{})) & set(data): p.append("key divergence changed")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY_PATH).read(),json.load(open(JSON_PATH))),[])
 def test_mutations(self):
  py=open(PY_PATH).read(); data=json.load(open(JSON_PATH))
  self.assertTrue(problems(py.replace("EXPECTED_CAP = 1.40","EXPECTED_CAP = 1.50"),data))
  bad=json.loads(json.dumps(data)); bad["limits"]["torque_cap_nm"]=1.5
  self.assertTrue(problems(py,bad))
if __name__=="__main__": unittest.main()
