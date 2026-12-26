"""Exact static contract for gazebo-dynamic/SUCTION_TIGHTNESS.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "SUCTION_TIGHTNESS.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 6964
    assert hashlib.sha256(data).hexdigest() == (
        "f91e821f4fb6056f180474f4c3ba438286342548d7f34513e54956c46c2897fa"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# التحقق المستقل من الشفط المحكم (tight suction) — Issue #74"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## الحكم",
        "## النموذج كما هو منفذ (`plugin/DeltaControl.cc`)",
        "## الأدلة (seed 7 / 42، من `results/` الحالية على main)",
        "## قبل / بعد",
        "## ما لم يُصلح هنا ولماذا",
        "## تحديث #83 — إحكام الشفط (Agent 4، إعادة تعيين من A2)",
    ]
