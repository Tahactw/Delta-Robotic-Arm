"""Exact static contract for gazebo-dynamic/KINEMATICS_NOTES.md (Delta #546).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "KINEMATICS_NOTES.md"
HEADINGS = [
    "# ملاحظات حركيات Delta",
    "## الفكرة العامة",
    "## الثوابت الهندسية",
    "## تعريف الزاوية",
    "## الاشتقاق لكل ذراع",
    "### إسقاط المسألة على مستوى واحد",
    "### حل المعادلة",
    "### شرط الوصول لمساحة العمل",
    "### اختيار الحل من الحلين",
    "## التحقق الهندسي بدون FK",
    "## حدود وملاحظات",
]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 7837, len(b)
    assert hashlib.sha256(b).hexdigest() == "7a3c90354350ebe876f6862bcef3fb25288255d031bfb365ea1df885d5fdbf71"
    lines = b.decode().splitlines()
    assert lines[0] == HEADINGS[0]
    assert [l for l in lines if l.startswith("#")] == HEADINGS

if __name__ == "__main__":
    test_contract()
    print("PASS kinematics notes exact contract")
