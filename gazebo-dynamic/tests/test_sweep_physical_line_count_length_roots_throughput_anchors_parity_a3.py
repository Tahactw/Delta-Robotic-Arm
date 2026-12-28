"""3048 sweep.py physical-line count/length roots vs THROUGHPUT.md (static).
Text only; target never imported/executed. Physical lines are splitlines();
documented set is exact sweep physical-line anchors.
"""
import pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text();LINES=SRC.splitlines();LENGTHS=[len(l) for l in LINES]
EXPECTED_LENGTHS=[22, 61, 0, 66, 26, 0, 73, 63, 63, 61, 0, 71, 65, 65, 63, 68, 67, 68, 64, 35, 66, 58, 63, 60, 58, 62, 62, 58, 58, 61, 56, 44, 60, 59, 62, 57, 58, 59, 53, 24, 66, 3, 15, 10, 16, 11, 9, 17, 10, 11, 0, 62, 39, 30, 0, 66, 29, 30, 65, 0, 0, 26, 70, 49, 43, 54, 28, 30, 45, 0, 0, 18, 50, 76, 24, 58, 68, 67, 67, 50, 12, 0, 0, 56, 60, 0, 62, 63, 60, 60, 59, 63, 41, 7, 16, 50, 36, 50, 37, 48, 23, 51, 57, 8, 70, 51, 52, 52, 29, 50, 18, 0, 0, 68, 27, 65, 50, 50, 53, 53, 26, 24, 56, 72, 48, 51, 62, 52, 63, 24, 23, 17, 69, 19, 61, 56, 60, 34, 22, 8, 32, 65, 47, 69, 45, 63, 68, 53, 54, 67, 53, 54, 58, 67, 59, 53, 54, 41, 47, 57, 35, 33, 30, 61, 60, 55, 59, 51, 63, 73, 63, 62, 62, 49, 26, 14, 0, 0, 17, 18, 25, 68, 46, 9, 59, 65, 13, 49, 64, 60, 48, 65, 49, 10, 56, 59, 56, 43, 12, 0, 0, 20, 53, 54, 52, 51, 68, 62, 63, 44, 51, 61, 59, 54, 68, 50, 52, 56, 42, 30, 36, 63, 24, 32, 28, 68, 64, 0, 0, 26, 20]
def test_exact_physical_line_count(): assert len(LINES)==231
def test_exact_physical_line_lengths(): assert LENGTHS==EXPECTED_LENGTHS
def test_exact_blank_comment_roots():
    assert sum(1 for l in LINES if not l.strip())==20
    assert sum(1 for l in LINES if l.strip().startswith('#'))==1
def test_exact_length_roots():
    assert max(LENGTHS)==76
    assert sum(1 for x in LENGTHS if x>80)==0
    assert [i+1 for i,x in enumerate(LENGTHS) if x>80]==[]
    assert sum(1 for l in LINES if l!=l.rstrip())==0
    assert SRC.endswith("\n") is True
def test_doc_physical_line_anchors_and_values():
    assert re.findall(r'(?i)physical-line\w*|physical line\w*',DOC)==[]
    assert 'sweep physical-line' not in DOC.lower()
    assert '12/12 verified' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
