"""3741 sweep.py ast-height subtree-height/roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Height = 0 for a node
with no child AST nodes, else 1 + max child height (ast.iter_child_nodes);
documented set is exact ast-height anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
def _walk():
    pairs=[]
    def h(node):
        ch=list(ast.iter_child_nodes(node))
        v=0 if not ch else 1+max(h(c) for c in ch)
        pairs.append((v,type(node).__name__));return v
    return h(ast.parse(SRC)),pairs
ROOT_H,PAIRS=_walk();H=[v for v,_ in PAIRS]
HIST=dict(sorted(collections.Counter(H).items()))
def test_exact_ast_height_counts():
    assert len(H)==1387
    assert ROOT_H==12
    assert len(HIST)==13
    assert sum(H)==1693
    assert max(H)==12
    assert statistics.median(H)==1
def test_height_buckets_and_histogram():
    assert [sum(v==0 for v in H),sum(1<=v<=2 for v in H),sum(3<=v<=5 for v in H),sum(6<=v<=9 for v in H),sum(v>=10 for v in H)]==[638, 521, 180, 45, 3]
    assert HIST=={0: 638, 1: 357, 2: 164, 3: 85, 4: 59, 5: 36, 6: 22, 7: 15, 8: 5, 9: 3, 10: 1, 11: 1, 12: 1}
def test_max_height_roots_singletons_top():
    assert dict(sorted(collections.Counter(t for v,t in PAIRS if v==max(H)).items()))=={'Module': 1}
    assert [k for k,v in HIST.items() if v==1]==[10, 11, 12]
    assert sorted(collections.Counter(H).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(0, 638), (1, 357), (2, 164), (3, 85), (4, 59), (5, 36), (6, 22), (7, 15), (8, 5), (9, 3)]
def test_absent_heights_pinned_zero():
    for k in [13]:
        assert HIST.get(k,0)==0
def test_doc_ast_height_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]height\w*",DOC)==[]
    assert re.findall(r"(?i)subtree[-_ ]height\w*",DOC)==[]
    assert len(re.findall(r"(?i)height\w*",DOC))==9
    assert 'sweep ast-height' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert DOC.count('cycle 10.36 s/cube')==2
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
