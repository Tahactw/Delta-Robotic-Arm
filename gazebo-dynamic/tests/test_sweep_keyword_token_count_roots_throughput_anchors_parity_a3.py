"""3228 sweep.py keyword-token count/roots vs THROUGHPUT.md (static).
Text only; target never imported/executed. Keyword tokens are tokenize
NAME tokens where keyword.iskeyword, excluding None/True/False constants;
documented set is exact sweep keyword-token anchors.
"""
import collections,io,keyword,pathlib,re,tokenize
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_bytes();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
TOKS=list(tokenize.tokenize(io.BytesIO(SRC).readline))
ROWS=[(t.start[0],t.start[1],t.string) for t in TOKS if t.type==tokenize.NAME and keyword.iskeyword(t.string) and t.string not in ("None","True","False")]
EXPECTED_ROWS=[(43, 0, 'import'), (44, 0, 'import'), (45, 0, 'import'), (46, 0, 'import'), (47, 0, 'import'), (48, 0, 'import'), (49, 0, 'import'), (50, 0, 'import'), (53, 0, 'import'), (53, 16, 'as'), (54, 0, 'import'), (62, 0, 'def'), (64, 34, 'if'), (64, 42, 'else'), (65, 4, 'with'), (65, 37, 'as'), (72, 0, 'def'), (74, 12, 'for'), (74, 32, 'in'), (76, 18, 'for'), (76, 24, 'in'), (76, 32, 'if'), (81, 4, 'return'), (84, 0, 'def'), (97, 4, 'if'), (97, 7, 'not'), (100, 4, 'if'), (104, 4, 'try'), (109, 4, 'except'), (109, 22, 'as'), (111, 4, 'return'), (114, 0, 'def'), (132, 4, 'if'), (132, 7, 'not'), (134, 8, 'if'), (139, 12, 'return'), (140, 4, 'try'), (143, 8, 'with'), (144, 63, 'as'), (159, 8, 'with'), (160, 51, 'as'), (172, 4, 'except'), (172, 21, 'as'), (176, 4, 'return'), (179, 0, 'def'), (180, 4, 'if'), (184, 4, 'else'), (186, 18, 'for'), (186, 27, 'in'), (188, 4, 'for'), (188, 39, 'in'), (193, 12, 'for'), (193, 18, 'in'), (193, 26, 'if'), (194, 4, 'if'), (195, 27, 'lambda'), (199, 4, 'return'), (202, 0, 'def'), (221, 4, 'if'), (223, 4, 'if'), (223, 16, 'is'), (226, 34, 'if'), (226, 51, 'else'), (227, 4, 'return'), (227, 30, 'if'), (227, 47, 'else'), (230, 0, 'if')]
EXPECTED_DIST={'as': 6, 'def': 6, 'else': 4, 'except': 2, 'for': 5, 'if': 14, 'import': 10, 'in': 5, 'is': 1, 'lambda': 1, 'not': 2, 'return': 6, 'try': 2, 'with': 3}
SOFT=[t.string for t in TOKS if t.type==tokenize.NAME and keyword.issoftkeyword(t.string)]
def test_exact_keyword_total_and_distinct():
    assert len(ROWS)==67
    assert len({r[2] for r in ROWS})==14
def test_exact_keyword_rows(): assert ROWS==EXPECTED_ROWS
def test_exact_keyword_distribution(): assert dict(sorted(collections.Counter(r[2] for r in ROWS).items()))==EXPECTED_DIST
def test_exact_keyword_roots():
    assert len(SOFT)==6
    assert dict(sorted(collections.Counter(SOFT).items()))=={'type': 6}
    assert sum(1 for r in ROWS if r[2] in ("None","True","False"))==0
def test_doc_keyword_token_anchors_and_values():
    assert re.findall(r'(?i)keyword-token\w*|keyword token\w*',DOC)==[]
    assert 'sweep keyword-token' not in DOC.lower()
    assert re.findall(r'(?i)keyword\w*',DOC)==[]
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
