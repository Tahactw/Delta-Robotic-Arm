"""Static number-token parity for pid_compare.py vs PID.md (Agent 3, #3319). Stdlib only; no target import/execution, no sim."""
import collections,io,os,re,tokenize
ROOT=os.path.join(os.path.dirname(__file__),"..")
SRC=open(os.path.join(ROOT,"scripts","pid_compare.py"),encoding="utf-8").read()
DOC=open(os.path.join(ROOT,"PID.md"),encoding="utf-8").read()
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
EXPECTED_ROWS=[(24, 16, '0', 'int'), (27, 17, '8.0', 'float'), (27, 22, '0.55', 'float'), (27, 28, '1.2', 'float'), (28, 20, '0.02', 'float'), (28, 26, '0.011', 'float'), (29, 29, '0.24', 'float'), (29, 35, '0.20', 'float'), (29, 41, '3.0', 'float'), (29, 46, '0.001', 'float'), (30, 17, '0.03', 'float'), (35, 10, '2', 'int'), (35, 64, '3.0', 'float'), (36, 75, '2', 'int'), (37, 36, '2', 'int'), (46, 30, '0.0', 'float'), (48, 27, '0.0', 'float'), (50, 37, '1', 'int'), (58, 62, '0.01', 'float'), (62, 11, '0.02', 'float'), (64, 27, '0.0', 'float'), (65, 52, '0.5', 'float'), (68, 29, '0.0', 'float'), (69, 54, '100', 'int'), (71, 45, '1000', 'int'), (73, 61, '1000', 'int'), (77, 52, '100', 'int'), (87, 31, '0', 'int'), (89, 67, '3', 'int'), (92, 61, '1000', 'int'), (93, 47, '1000', 'int'), (96, 30, '100', 'int'), (102, 65, '0', 'int'), (103, 62, '1', 'int'), (115, 28, '0.0', 'float'), (116, 24, '0.0', 'float'), (116, 29, '0.05', 'float'), (119, 26, '0.05', 'float'), (119, 32, '0', 'int'), (120, 24, '0.0', 'float'), (120, 29, '0.3', 'float'), (120, 34, '0.6', 'float'), (120, 39, '1.2', 'float'), (120, 44, '2.4', 'float'), (120, 49, '4.8', 'float'), (123, 38, '1', 'int'), (126, 68, '0.0', 'float'), (131, 33, '2', 'int'), (147, 29, '2', 'int'), (147, 32, '2', 'int'), (147, 44, '11', 'int'), (147, 48, '7', 'int'), (148, 35, '0.0', 'float'), (148, 40, '0.05', 'float'), (151, 17, '0', 'int'), (151, 33, '0', 'int'), (151, 55, '1', 'int'), (153, 17, '1', 'int'), (153, 33, '0', 'int'), (153, 55, '3', 'int'), (155, 13, '0', 'int'), (155, 69, '0.8', 'float'), (156, 13, '0', 'int'), (157, 13, '1', 'int'), (158, 13, '1', 'int'), (159, 24, '0', 'int'), (159, 38, '1', 'int'), (160, 39, '0.3', 'float'), (164, 67, '130', 'int'), (165, 33, '2', 'int')]
EXPECTED_DIST={'0': 10, '0.0': 9, '0.001': 1, '0.01': 1, '0.011': 1, '0.02': 2, '0.03': 1, '0.05': 3, '0.20': 1, '0.24': 1, '0.3': 2, '0.5': 1, '0.55': 1, '0.6': 1, '0.8': 1, '1': 8, '1.2': 2, '100': 3, '1000': 4, '11': 1, '130': 1, '2': 7, '2.4': 1, '3': 2, '3.0': 2, '4.8': 1, '7': 1, '8.0': 1}
EXPECTED_TOP10=[('0', 10), ('0.0', 9), ('1', 8), ('2', 7), ('1000', 4), ('0.05', 3), ('100', 3), ('0.02', 2), ('0.3', 2), ('1.2', 2)]
def test_exact_number_token_stats():
    k=collections.Counter(classify(v) for v in VALS);c=collections.Counter(VALS)
    assert (len(VALS),len(c),k["int"],k["float"],k["hex"],k["oct"],k["bin"],k["complex"],sum("_" in v for v in VALS),sum(v==1 for v in c.values()))==(70, 28, 37, 33, 0, 0, 0, 0, 0, 16)
def test_exact_number_token_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_number_token_distribution(): assert dict(sorted(collections.Counter(VALS).items()))==EXPECTED_DIST
def test_exact_number_token_roots():
    assert sorted(collections.Counter(VALS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==EXPECTED_TOP10
    assert [classify(x) for x in ("0x1","0o1","0b1","1j","1e3","1_000")]==["hex","oct","bin","complex","float","int"]
def test_doc_number_token_anchors_and_values():
    assert re.findall(r'(?i)number-token\w*|number token\w*',DOC)==[]
    assert 'pid-compare number-token' not in DOC.lower()
    assert re.findall(r'(?i)number_token\w*',DOC)==[]
    assert re.findall(r'\bNUMBER\b',DOC)==[]
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
