"""Static number-token parity for sweep.py vs THROUGHPUT.md (Agent 3, #3321). Stdlib only; no target import/execution, no sim."""
import collections,io,os,re,tokenize
ROOT=os.path.join(os.path.dirname(__file__),"..")
SRC=open(os.path.join(ROOT,"scripts","sweep.py"),encoding="utf-8").read()
DOC=open(os.path.join(ROOT,"THROUGHPUT.md"),encoding="utf-8").read()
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
EXPECTED_ROWS=[(52, 16, '0', 'int'), (57, 9, '0.100', 'float'), (57, 16, '0.150', 'float'), (57, 23, '0.200', 'float'), (58, 12, '50', 'int'), (58, 16, '200', 'int'), (58, 21, '350', 'int'), (58, 26, '500', 'int'), (59, 8, '4.6', 'float'), (59, 13, '7.57', 'float'), (59, 19, '9.0', 'float'), (59, 24, '11.0', 'float'), (64, 23, '0', 'int'), (81, 11, '0', 'int'), (114, 66, '4', 'int'), (124, 43, '1000', 'int'), (136, 51, '300', 'int'), (137, 57, '1', 'int'), (145, 43, '1', 'int'), (173, 58, '300', 'int'), (174, 47, '1', 'int'), (199, 11, '0', 'int'), (214, 49, '11.0', 'float'), (215, 50, '4', 'int'), (215, 62, '3', 'int'), (215, 65, '4', 'int'), (216, 48, '7', 'int'), (217, 49, '12', 'int'), (218, 51, '1500', 'int')]
EXPECTED_DIST={'0': 4, '0.100': 1, '0.150': 1, '0.200': 1, '1': 3, '1000': 1, '11.0': 2, '12': 1, '1500': 1, '200': 1, '3': 1, '300': 2, '350': 1, '4': 3, '4.6': 1, '50': 1, '500': 1, '7': 1, '7.57': 1, '9.0': 1}
EXPECTED_TOP10=[('0', 4), ('1', 3), ('4', 3), ('11.0', 2), ('300', 2), ('0.100', 1), ('0.150', 1), ('0.200', 1), ('1000', 1), ('12', 1)]
def test_exact_number_token_stats():
    k=collections.Counter(classify(v) for v in VALS);c=collections.Counter(VALS)
    assert (len(VALS),len(c),k["int"],k["float"],k["hex"],k["oct"],k["bin"],k["complex"],sum("_" in v for v in VALS),sum(v==1 for v in c.values()))==(29, 20, 21, 8, 0, 0, 0, 0, 0, 15)
def test_exact_number_token_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_number_token_distribution(): assert dict(sorted(collections.Counter(VALS).items()))==EXPECTED_DIST
def test_exact_number_token_roots():
    assert sorted(collections.Counter(VALS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==EXPECTED_TOP10
    assert [classify(x) for x in ("0x1","0o1","0b1","1j","1e3","1_000")]==["hex","oct","bin","complex","float","int"]
def test_doc_number_token_anchors_and_values():
    assert re.findall(r'(?i)number-token\w*|number token\w*',DOC)==[]
    assert 'sweep number-token' not in DOC.lower()
    assert re.findall(r'(?i)number_token\w*',DOC)==[]
    assert re.findall(r'\bNUMBER\b',DOC)==[]
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
