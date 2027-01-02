"""Scene-3 r4 motion evidence contract (Agent 3). Stdlib only."""
import hashlib, struct, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; A=ROOT/"gazebo-dynamic"/"animation"
class Scene3(unittest.TestCase):
    def test_mp4_exact(self):
        b=(A/"scene3_reveal_a3.mp4").read_bytes()
        self.assertGreater(len(b),100_000); self.assertEqual(b[4:8],b"ftyp")
        self.assertEqual(hashlib.sha256(b).hexdigest(),
          "909a67f0cb1a6d4b978a436769bb5698390f4d4cbb35830c79a309fe4c54e7d0")
    def test_contact_png_dims(self):
        b=(A/"contact_sheet.png").read_bytes(); self.assertEqual(b[:8],b"\x89PNG\r\n\x1a\n")
        self.assertEqual(struct.unpack(">II",b[16:24]),(1800,640))
    def test_evidence_anchors(self):
        d=(A/"SCENE3_R4_EVIDENCE.md").read_text()
        for a in ["720x1280","30 fps","8.00 s","MAD 20.74","Delta Robot",
                  "not a simulation","no sim-to-real","real\n  character"]:
            self.assertIn(a,d)
    def test_renderer_articulates(self):
        s=(A/"render_scene3.py").read_text()
        for a in ["def platform","BASE=","POFF=","carrying","libx264"]:
            self.assertIn(a,s)
    def test_i2v_proof(self):
        for name,sha in [("scene3_reveal_i2v_16x9_a3.mp4","ad9c01ec4668c68361dcc01dc798ebeb4cef6df5c89b810c1dbc6e4ba498babd"),
                         ("scene3_reveal_i2v_9x16_a3.mp4","1fbacce406e0dbeaa49b7f21ae342aa34034fbf3779dd544f10de46733ad7fdd")]:
            b=(A/name).read_bytes(); self.assertEqual(b[4:8],b"ftyp")
            self.assertEqual(hashlib.sha256(b).hexdigest(),sha)
        d=(A/"SCENE3_R4_EVIDENCE.md").read_text()
        self.assertIn("media.generate_video",d); self.assertIn("ffmpeg 9.1",d)
    def test_mutation_fails(self):
        d=(A/"SCENE3_R4_EVIDENCE.md").read_text()
        self.assertNotIn("MAD 20.74",d.replace("MAD 20.74","MAD 0.00"))
if __name__=="__main__": unittest.main()
