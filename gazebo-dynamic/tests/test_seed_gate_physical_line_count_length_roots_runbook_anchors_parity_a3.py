"""3047 seed_gate.py physical-line count/length roots vs RUNBOOK.md (static).
Text only; target never imported/executed. Physical lines are splitlines();
documented set is exact seed-gate physical-line anchors.
"""
import pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();LINES=SRC.splitlines();LENGTHS=[len(l) for l in LINES]
EXPECTED_LENGTHS=[22, 64, 0, 71, 70, 68, 0, 71, 68, 66, 71, 66, 71, 66, 0, 66, 58, 69, 57, 0, 67, 68, 53, 0, 70, 53, 65, 65, 44, 68, 69, 0, 58, 70, 67, 65, 70, 61, 0, 9, 47, 70, 54, 83, 59, 3, 0, 34, 0, 15, 10, 11, 11, 9, 10, 15, 48, 24, 47, 0, 23, 69, 36, 33, 32, 32, 65, 0, 0, 27, 70, 0, 0, 10, 17, 13, 18, 25, 21, 44, 21, 43, 42, 42, 27, 53, 0, 13, 29, 32, 0, 0, 10, 17, 62, 60, 58, 58, 28, 0, 0, 58, 25, 61, 77, 16, 0, 0, 74, 74, 54, 26, 70, 8, 59, 70, 78, 34, 67, 32, 51, 96, 45, 53, 51, 18, 66, 74, 35, 79, 40, 0, 0, 82, 8, 39, 35, 89, 32, 88, 16, 0, 0, 103, 83, 54, 26, 71, 29, 22, 8, 80, 43, 48, 46, 102, 74, 34, 104, 62, 100, 24, 76, 48, 17, 69, 39, 59, 67, 19, 48, 23, 97, 0, 0, 86, 70, 87, 41, 5, 24, 18, 20, 34, 26, 50, 22, 37, 35, 38, 38, 5, 14, 94, 84, 81, 81, 5, 53, 69, 18, 35, 91, 13, 17, 0, 0, 98, 32, 70, 17, 45, 75, 0, 0, 74, 13, 31, 58, 66, 64, 90, 5, 14, 77, 37, 5, 24, 21, 21, 27, 65, 45, 43, 73, 47, 9, 34, 49, 44, 83, 27, 0, 0, 19, 20, 18, 6, 19, 26, 22, 47, 44, 38, 30, 27, 10, 20, 70, 88, 9, 86, 17, 40, 58, 59, 63, 53, 9, 0, 0, 27, 75, 28, 0, 68, 112, 25, 33, 0, 29, 0, 52, 50, 33, 48, 16, 62, 36, 47, 81, 0, 25, 53, 38, 97, 51, 105, 51, 103, 52, 49, 101, 43, 73, 40, 70, 48, 73, 101, 72, 57, 77, 54, 73, 35, 75, 0, 71, 46, 29, 33, 77, 45, 82, 88, 101, 0, 95, 31, 0, 0, 39, 25, 31, 27, 20, 20, 12, 28, 26, 72, 29, 30, 17, 62, 16, 0, 0, 46, 73, 24, 22, 18, 83, 73, 5, 83, 77, 89, 102, 104, 61, 61, 83, 60, 60, 76, 59, 59, 75, 59, 59, 89, 17, 0, 0, 54, 78, 22, 30, 28, 55, 53, 51, 51, 21, 5, 50, 49, 99, 20, 27, 58, 16, 84, 74, 16, 19, 30, 27, 63, 5, 8, 39, 58, 28, 47, 16, 17, 26, 45, 73, 58, 21, 9, 47, 53, 0, 0, 26, 28]
def test_exact_physical_line_count(): assert len(LINES)==422
def test_exact_physical_line_lengths(): assert LENGTHS==EXPECTED_LENGTHS
def test_exact_blank_comment_roots():
    assert sum(1 for l in LINES if not l.strip())==49
    assert sum(1 for l in LINES if l.strip().startswith('#'))==3
def test_exact_length_roots():
    assert max(LENGTHS)==112
    assert sum(1 for x in LENGTHS if x>80)==43
    assert [i+1 for i,x in enumerate(LENGTHS) if x>80]==[44, 122, 134, 138, 140, 144, 145, 156, 159, 161, 173, 176, 178, 194, 195, 196, 197, 203, 208, 222, 241, 260, 262, 277, 291, 296, 298, 300, 303, 310, 325, 326, 327, 329, 355, 358, 360, 361, 362, 365, 374, 391, 396]
    assert sum(1 for l in LINES if l!=l.rstrip())==0
    assert SRC.endswith("\n") is True
def test_doc_physical_line_anchors_and_values():
    assert re.findall(r'(?i)physical-line\w*|physical line\w*',DOC)==[]
    assert 'seed-gate physical-line' not in DOC.lower()
    assert 'seed_gate' not in DOC
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
