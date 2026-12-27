import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC=os.path.join(ROOT,"gazebo-dynamic/ESTOP.md")
NODE=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
def problems(doc_text,node_text):
 p=[]
 for s in ("`/delta/estop`","ROS2 `std_msgs/Bool`","gz `gz.msgs.Boolean`",
           "publish `true`","Latched","publish explicit `false`","dropped, not queued"):
  if s not in doc_text: p.append(s)
 tree=ast.parse(node_text); sub=None; adv=None
 for n in ast.walk(tree):
  if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute):
   if n.func.attr=="create_subscription" and len(n.args)>=2:
    try:
     if ast.literal_eval(n.args[1])=="/delta/estop": sub=n.args[0].id
    except Exception: pass
   if n.func.attr=="advertise" and len(n.args)==2:
    try:
     if ast.literal_eval(n.args[0])=="/delta/estop": adv=n.args[1].id
    except Exception: pass
 if sub!="Bool": p.append("subscription Bool")
 if adv!="Boolean": p.append("advertise Boolean")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(DOC).read(),open(NODE).read()),[])
 def test_mutations(self):
  doc,node=open(DOC).read(),open(NODE).read()
  self.assertTrue(problems(doc.replace("std_msgs/Bool","std_msgs/String"),node))
  self.assertTrue(problems(doc,node.replace('advertise("/delta/estop", Boolean)','advertise("/delta/estop", StringMsg)')))
  self.assertTrue(problems(doc.replace("dropped, not queued","queued"),node))
if __name__=="__main__": unittest.main()
