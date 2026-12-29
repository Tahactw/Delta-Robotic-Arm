"""3046 pid_compare.py physical-line count/length roots vs PID.md (static).
Text only; target never imported/executed. Physical lines are splitlines();
documented set is exact pid-compare physical-line anchors.
"""
import pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();LINES=SRC.splitlines();LENGTHS=[len(l) for l in LINES]
EXPECTED_LENGTHS=[43, 0, 70, 67, 0, 66, 70, 69, 71, 70, 57, 64, 68, 21, 65, 64, 59, 62, 0, 59, 65, 3, 41, 45, 70, 0, 31, 68, 51, 58, 0, 0, 29, 50, 67, 76, 38, 58, 42, 24, 0, 0, 29, 69, 51, 34, 60, 48, 13, 40, 18, 22, 35, 40, 43, 61, 37, 67, 75, 22, 20, 24, 64, 31, 56, 12, 43, 66, 59, 31, 50, 36, 66, 65, 35, 65, 56, 11, 0, 0, 27, 25, 38, 19, 39, 17, 33, 54, 70, 16, 30, 66, 52, 40, 77, 40, 64, 79, 69, 9, 41, 68, 65, 0, 0, 11, 34, 57, 70, 51, 26, 44, 0, 26, 51, 35, 44, 59, 34, 54, 15, 25, 40, 46, 0, 72, 46, 58, 28, 72, 35, 65, 31, 25, 75, 72, 38, 34, 52, 78, 66, 67, 0, 21, 25, 35, 64, 47, 34, 53, 73, 41, 73, 41, 73, 75, 46, 40, 47, 43, 64, 46, 22, 71, 36, 0, 0, 26, 10]
def test_exact_physical_line_count(): assert len(LINES)==169
def test_exact_physical_line_lengths(): assert LENGTHS==EXPECTED_LENGTHS
def test_exact_blank_comment_roots():
    assert sum(1 for l in LINES if not l.strip())==17
    assert sum(1 for l in LINES if l.strip().startswith('#'))==0
def test_exact_length_roots():
    assert max(LENGTHS)==79
    assert sum(1 for x in LENGTHS if x>80)==0
    assert [i+1 for i,x in enumerate(LENGTHS) if x>80]==[]
    assert sum(1 for l in LINES if l!=l.rstrip())==0
    assert SRC.endswith("\n") is True
def test_doc_physical_line_anchors_and_values():
    assert re.findall(r'(?i)physical-line\w*|physical line\w*',DOC)==[]
    assert 'pid-compare physical-line' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
