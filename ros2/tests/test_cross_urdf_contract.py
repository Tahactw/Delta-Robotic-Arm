"""Cross-URDF documented-difference contract (#284). No dynamics claim."""
import os, re, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..","..")
XACRO=os.path.join(ROOT,"ros2","delta_description","urdf","delta.urdf.xacro")
URDF=os.path.join(ROOT,"gazebo-dynamic","ros2","urdf","delta_robot.urdf")
def check(xacro,urdf):
    for text in (xacro,urdf):
        assert 'effort="1.40"' in text
        for j in ("motor0","motor1","motor2"): assert f'name="{j}"' in text
    for const in ("0.07465","0.0347","0.1299","0.3157"): assert const in xacro
    # documented difference: xacro placeholder limits vs SDF limits, with provenance
    assert '<limit lower="-0.9" upper="1.9" effort="1.40" velocity="8.0"/>' in xacro
    assert "PLACEHOLDER" in xacro and "-0.35..1.45" in xacro
    assert '<limit lower="-0.35" upper="1.45" effort="1.40" velocity="10.47"/>' in urdf
class TestCrossUrdf(unittest.TestCase):
    def test_contract(self): check(open(XACRO).read(),open(URDF).read())
    def test_mutation_fails(self):
        x,u=open(XACRO).read(),open(URDF).read()
        with self.assertRaises(AssertionError): check(x,u.replace('upper="1.45"','upper="1.60"'))
        with self.assertRaises(AssertionError): check(x.replace('upper="1.9"','upper="2.0"'),u)
if __name__=="__main__": unittest.main(verbosity=2)
