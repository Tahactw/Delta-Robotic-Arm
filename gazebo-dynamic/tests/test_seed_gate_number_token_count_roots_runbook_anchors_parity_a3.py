"""Static number-token parity for seed_gate.py vs RUNBOOK.md (Agent 3, #3320). Stdlib only; no target import/execution, no sim."""
import collections,io,os,re,tokenize
ROOT=os.path.join(os.path.dirname(__file__),"..")
SRC=open(os.path.join(ROOT,"scripts","seed_gate.py"),encoding="utf-8").read()
DOC=open(os.path.join(ROOT,"RUNBOOK.md"),encoding="utf-8").read()
def classify(s):
    u=s.replace("_","").lower()
    if u.startswith("0x"): return "hex"
    if u.startswith("0o"): return "oct"
    if u.startswith("0b"): return "bin"
    if u.endswith("j"): return "complex"
    if "." in u or "e" in u: return "float"
    return "int"
TOKS=[t for t in tokenize.generate_tokens(io.StringIO(SRC).readline) if t.type==tokenize.NUMBER]
VALS=[t.string for t in TOKS]
ROWS=[(t.start[0],t.start[1],t.string,classify(t.string)) for t in TOKS]
EXPECTED_ROWS=[(61, 17, '7', 'int'), (61, 20, '42', 'int'), (62, 14, '1.40', 'float'), (63, 31, '100.0', 'float'), (64, 30, '0.5', 'float'), (65, 29, '5.0', 'float'), (66, 29, '5.0', 'float'), (77, 17, '0', 'int'), (78, 24, '0', 'int'), (79, 20, '0', 'int'), (81, 20, '0', 'int'), (85, 26, '0', 'int'), (126, 16, '0', 'int'), (129, 15, '0', 'int'), (150, 21, '0', 'int'), (160, 59, '2', 'int'), (166, 42, '1', 'int'), (166, 46, '1e-9', 'float'), (167, 38, '1', 'int'), (173, 68, '100.0', 'float'), (186, 25, '100.0', 'float'), (247, 16, '7', 'int'), (249, 17, '6', 'int'), (250, 24, '6', 'int'), (251, 20, '6', 'int'), (252, 32, '0.2', 'float'), (252, 37, '0.3', 'float'), (252, 42, '0.4', 'float'), (253, 29, '0.1', 'float'), (253, 34, '0.2', 'float'), (253, 39, '0.3', 'float'), (266, 32, '0.011', 'float'), (288, 47, '7', 'int'), (291, 38, '0', 'int'), (291, 70, '0', 'int'), (295, 36, '5', 'int'), (297, 36, '0.6', 'float'), (297, 41, '0.6', 'float'), (297, 46, '0.6', 'float'), (299, 36, '0.1', 'float'), (299, 41, '0.1', 'float'), (299, 46, '6.0', 'float'), (302, 33, '1.40', 'float'), (302, 39, '0.0', 'float'), (302, 44, '0.0', 'float'), (310, 56, '42', 'int'), (310, 69, '6', 'int'), (310, 82, '6', 'int'), (310, 97, '6', 'int'), (312, 33, '0.2', 'float'), (312, 52, '0.3', 'float'), (314, 30, '0.1', 'float'), (314, 49, '0.3', 'float'), (316, 33, '7', 'int'), (323, 75, '0', 'int'), (324, 43, '5', 'int'), (325, 80, '1', 'int'), (326, 86, '2', 'int'), (327, 99, '2', 'int'), (330, 11, '1', 'int'), (330, 30, '0', 'int'), (351, 70, '0', 'int'), (390, 47, '0', 'int'), (392, 19, '2', 'int'), (393, 25, '0', 'int'), (395, 15, '2', 'int'), (396, 41, '100', 'int'), (396, 80, '100', 'int'), (398, 15, '2', 'int'), (409, 15, '2', 'int'), (415, 18, '2', 'int'), (418, 11, '0', 'int'), (418, 52, '1', 'int')]
EXPECTED_DIST={'0': 16, '0.0': 2, '0.011': 1, '0.1': 4, '0.2': 3, '0.3': 4, '0.4': 1, '0.5': 1, '0.6': 3, '1': 5, '1.40': 2, '100': 2, '100.0': 3, '1e-9': 1, '2': 8, '42': 2, '5': 2, '5.0': 2, '6': 6, '6.0': 1, '7': 4}
EXPECTED_TOP10=[('0', 16), ('2', 8), ('6', 6), ('1', 5), ('0.1', 4), ('0.3', 4), ('7', 4), ('0.2', 3), ('0.6', 3), ('100.0', 3)]
def test_exact_number_token_stats():
    k=collections.Counter(classify(v) for v in VALS);c=collections.Counter(VALS)
    assert (len(VALS),len(c),k["int"],k["float"],k["hex"],k["oct"],k["bin"],k["complex"],sum("_" in v for v in VALS),sum(v==1 for v in c.values()))==(73, 21, 45, 28, 0, 0, 0, 0, 0, 5)
def test_exact_number_token_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_number_token_distribution(): assert dict(sorted(collections.Counter(VALS).items()))==EXPECTED_DIST
def test_exact_number_token_roots():
    assert sorted(collections.Counter(VALS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==EXPECTED_TOP10
    assert [classify(x) for x in ("0x1","0o1","0b1","1j","1e3","1_000")]==["hex","oct","bin","complex","float","int"]
def test_doc_number_token_anchors_and_values():
    assert re.findall(r'(?i)number-token\w*|number token\w*',DOC)==[]
    assert 'seed-gate number-token' not in DOC.lower()
    assert re.findall(r'(?i)number_token\w*',DOC)==[]
    assert re.findall(r'\bNUMBER\b',DOC)==[]
    assert 'seed_gate' not in DOC
    assert '1.40 N·m' in DOC
    assert '6/6 verified' in DOC
