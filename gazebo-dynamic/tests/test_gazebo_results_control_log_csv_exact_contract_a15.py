"""Static exact-pin contract gazebo-dynamic/results/control_log.csv (#1180)."""
import hashlib, struct, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "results" / "control_log.csv"
EXPECTED_SIZE = 352439
EXPECTED_SHA256 = "a8de3be0240078f321aba99edada4c74fa57724f42d21262f50aa175aff50940"
HEADER = [b't,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm', b'0.001,0.103656,0.103656,0.103656,-0.29839,-0.29839,-0.29839,0,0,0.3539,0,-1,1.38778e-14', b'0.012,0.00740812,0.00740813,0.00740813,-0.10319,-0.103191,-0.103191,-1.20186e-13,-1.09995e-09,0.352872,0,-1,0.0649476', b'0.023,0.01802,0.01802,0.01802,-0.139078,-0.139079,-0.139079,1.24043e-13,-7.72198e-09,0.351498,0,-1,0.0469249', b'0.033,0.0264129,0.0264129,0.0264129,-0.141785,-0.141784,-0.141784,4.90496e-13,-1.8557e-08,0.350395,0,-1,0.0441698', b'0.044,0.0343434,0.0343434,0.0343434,-0.141595,-0.141594,-0.141594,7.07371e-13,-3.07505e-08,0.349346,0,-1,0.0443307', b'0.054,0.0405382,0.0405382,0.0405382,-0.140886,-0.140884,-0.140884,7.41057e-13,-3.89093e-08,0.348523,0,-1,0.0439093', b'0.064,0.0459006,0.0459006,0.0459006,-0.140148,-0.140147,-0.140147,7.46196e-13,-4.45632e-08,0.347808,0,-1,0.0433392']
FIELDS = (3143, [b'33.52,0.0776455,0.0801365,0.0850746,-0.150746,-0.144583,-0.129606,-0.000528215,0.000633087,0.343091,0,-1,0.0764336', b'33.531,0.078018,0.0801423,0.0847313,-0.156021,-0.143463,-0.126069,-0.000481072,0.000533888,0.343089,0,-1,0.0795882', b'33.542,0.078433,0.0801423,0.0843811,-0.160859,-0.143205,-0.123319,-0.000436519,0.00042944,0.343085,0,-1,0.0815941'])
def errors(raw):
    errs=[]
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-file pin differs")
    if raw.splitlines()[:8]!=HEADER: errs.append("STEP header differs")
    ls=raw.splitlines()
    if (len(ls),ls[-3:])!=FIELDS: errs.append("STEP line count/tail differs")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.data=SRC.read_bytes()
    def test_contract(self): self.assertEqual(errors(self.data),[])
    def test_mutations_fail(self):
        for app in [b"Verified canonical.\n","تم التحقق.\n".encode(),b"extra\n",b"\x00"]:
            self.assertTrue(errors(self.data+app),app)
        self.assertTrue(errors(self.data[:-1]))
        self.assertTrue(errors(self.data[64:]+self.data[:64]))
        self.assertTrue(errors(self.data+self.data[:64]))
        t=bytearray(self.data); t[100]^=1
        self.assertTrue(errors(bytes(t)))
if __name__=="__main__": unittest.main()
