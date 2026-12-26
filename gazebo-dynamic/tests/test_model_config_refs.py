"""model.config/SDF mesh-reference contract (#292). Static XML only."""
import os, re, unittest, xml.etree.ElementTree as ET
ROOT=os.path.join(os.path.dirname(__file__),"..","..")
MODELS=[("models","Delta"),("models","DeltaFixed")]
def check(root=ROOT,models=MODELS):
    empty=set()
    for parent,name in models:
        cfg=os.path.join(root,parent,name,"model.config")
        model=ET.parse(cfg).getroot()
        assert model.findtext("name")==name
        sdf_name=model.find("sdf").text.strip()
        sdf=os.path.join(root,parent,name,sdf_name)
        assert os.path.isfile(sdf), sdf
        for uri in re.findall(r"model://([^<]+)",open(sdf).read()):
            path=os.path.join(root,"models",uri)
            assert os.path.isfile(path), uri
            if os.path.getsize(path)==0: empty.add(uri)
    assert empty==set(), empty
class TestModelRefs(unittest.TestCase):
    def test_refs(self): check()
    def test_mutation_fails(self):
        with self.assertRaises((AssertionError,FileNotFoundError)): check(models=[("models","Nope")])
if __name__=="__main__": unittest.main(verbosity=2)
