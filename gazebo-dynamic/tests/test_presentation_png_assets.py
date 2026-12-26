import os,struct,unittest,zlib
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ASSETS={"gazebo-dynamic/results/final_frame.png":(1280,720),"gazebo-dynamic/results/pid_compare.png":(1430,910)}
def problems(data,w,h):
 p=[]
 if not data or data[:8]!=b"\x89PNG\r\n\x1a\n": return ["signature"]
 if len(data)<33: return ["truncated"]
 length,typ=struct.unpack(">I4s",data[8:16])
 if typ!=b"IHDR" or length!=13: p.append("IHDR")
 ihdr=data[16:29]; crc=struct.unpack(">I",data[29:33])[0]
 if zlib.crc32(b"IHDR"+ihdr)&0xffffffff!=crc: p.append("CRC")
 width,height,depth,colour=struct.unpack(">IIBB",ihdr[:10])
 if (width,height)!=(w,h): p.append("dimensions")
 if depth not in (1,2,4,8,16) or colour not in (0,2,3,4,6): p.append("format")
 if not data.endswith(b"\x00\x00\x00\x00IEND\xaeB`\x82"): p.append("IEND")
 return p
class T(unittest.TestCase):
 def test_assets(self):
  for rel,(w,h) in ASSETS.items():
   data=open(os.path.join(ROOT,rel),"rb").read(); self.assertEqual(problems(data,w,h),[],rel)
 def test_mutations(self):
  rel,(w,h)=next(iter(ASSETS.items())); data=open(os.path.join(ROOT,rel),"rb").read()
  self.assertTrue(problems(data[:20],w,h))
  bad=bytearray(data); bad[29]^=1; self.assertTrue(problems(bytes(bad),w,h))
  self.assertTrue(problems(data,w+1,h)); self.assertTrue(problems(data[:-12],w,h))
if __name__=="__main__": unittest.main()
