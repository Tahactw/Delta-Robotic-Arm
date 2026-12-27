import ast,json,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
JSON_PATH=os.path.join(ROOT,"gazebo-dynamic/hardware_interface.json")
CONTROL=os.path.join(ROOT,"gazebo-dynamic/scripts/control.py")
def problems(data,control_text):
 p=[]
 cap=data.get("limits",{}).get("torque_cap_nm")
 if cap!=1.40: p.append("json cap")
 tree=ast.parse(control_text); found=None
 for n in tree.body:
  if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="TORQUE_CAP_NM" for t in n.targets):
   found=ast.literal_eval(n.value)
 if found!=1.40 or found!=cap: p.append("control cap parity")
 if abs(0.52*3*0.90-1.404)>1e-9 or abs(round(0.52*3*0.90,2)-1.40)>1e-9: p.append("derivation")
 deriv=data.get("limits",{}).get("torque_cap_derivation","")
 for s in ("0.52","3:1","0.90","1.404","1.40"):
  if s not in deriv: p.append("derivation text "+s)
 if not any("hard torque saturation at ±1.40" in s for s in data.get("safety",[])): p.append("saturation anchor")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(json.load(open(JSON_PATH)),open(CONTROL).read()),[])
 def test_mutations(self):
  data=json.load(open(JSON_PATH)); text=open(CONTROL).read()
  bad=json.loads(json.dumps(data)); bad["limits"]["torque_cap_nm"]=1.50
  self.assertTrue(problems(bad,text))
  self.assertTrue(problems(data,text.replace("TORQUE_CAP_NM = 1.40","TORQUE_CAP_NM = 1.50")))
if __name__=="__main__": unittest.main()
