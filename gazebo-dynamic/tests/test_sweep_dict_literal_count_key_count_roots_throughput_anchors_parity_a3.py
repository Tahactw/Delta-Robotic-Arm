"""2748 sweep.py dict-literal count/key-count roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Dict nodes and their key counts; documented set is exact
sweep dict-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Dict)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.keys),tuple(type(k).__name__ if k else None for k in x.keys),tuple(type(v).__name__ for v in x.values)) for x in NODES]
KEYS=[r[1] for r in ROWS]
def test_exact_dict_literal_count(): assert len(NODES)==3
def test_exact_dict_literal_rows(): assert ROWS==[(105, 5, ('Constant', 'Constant', 'Constant', 'Constant', 'Constant'), ('Call', 'Call', 'Call', 'Call', 'Call')), (116, 6, ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'), ('Call', 'Call', 'Call', 'Call', 'Call', 'Call')), (123, 16, ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'), ('Constant', 'Name', 'Call', 'Name', 'Name', 'Name', 'Name', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'))]
def test_exact_dict_key_count_list(): assert KEYS==[5, 6, 16] and sorted(KEYS)==[5, 6, 16]
def test_exact_dict_key_counts(): assert {e:KEYS.count(e) for e in set(KEYS)}=={5: 1, 6: 1, 16: 1}
def test_doc_dict_literal_anchors_and_values():
    assert re.findall(r'(?i)dict[- ]literal',DOC)==[]
    assert 'sweep dict-literal' not in DOC.lower()
    assert '12/12' in DOC
    assert '10.36' in DOC
    assert '0.79' in DOC
    assert '13.0' in DOC
    assert re.findall(r'(?i)dict\w*',DOC)==[]
