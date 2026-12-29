"""3739 pid_compare.py ast-height subtree-height/roots vs PID.md (static).
AST/text only; target never imported/executed. Height = 0 for a node
with no child AST nodes, else 1 + max child height (ast.iter_child_nodes);
documented set is exact ast-height anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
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
    assert len(H)==1606
    assert ROOT_H==14
    assert len(HIST)==15
    assert sum(H)==1986
    assert max(H)==14
    assert statistics.median(H)==1.0
def test_height_buckets_and_histogram():
    assert [sum(v==0 for v in H),sum(1<=v<=2 for v in H),sum(3<=v<=5 for v in H),sum(6<=v<=9 for v in H),sum(v>=10 for v in H)]==[753, 587, 203, 53, 10]
    assert HIST=={0: 753, 1: 417, 2: 170, 3: 97, 4: 66, 5: 40, 6: 28, 7: 12, 8: 9, 9: 4, 10: 3, 11: 3, 12: 2, 13: 1, 14: 1}
def test_max_height_roots_singletons_top():
    assert dict(sorted(collections.Counter(t for v,t in PAIRS if v==max(H)).items()))=={'Module': 1}
    assert [k for k,v in HIST.items() if v==1]==[13, 14]
    assert sorted(collections.Counter(H).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(0, 753), (1, 417), (2, 170), (3, 97), (4, 66), (5, 40), (6, 28), (7, 12), (8, 9), (9, 4)]
def test_absent_heights_pinned_zero():
    for k in [15]:
        assert HIST.get(k,0)==0
def test_doc_ast_height_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]height\w*",DOC)==[]
    assert re.findall(r"(?i)subtree[-_ ]height\w*",DOC)==[]
    assert re.findall(r"(?i)height\w*",DOC)==[]
    assert 'pid-compare ast-height' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
