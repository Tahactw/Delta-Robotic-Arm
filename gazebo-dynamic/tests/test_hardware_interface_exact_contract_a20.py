"""Exact static contract for gazebo-dynamic/HARDWARE_INTERFACE.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "HARDWARE_INTERFACE.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 6215
    assert hashlib.sha256(data).hexdigest() == (
        "3cc0973ac364f7c5bb7bd658fcece51295615065ab9a9b4ba2f823a283a88d97"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# تحضير واجهة الهاردوير (Hardware Interface Prep) — Issue #77"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## 1. الإشارات الحالية (محاكاة)",
        "## 2. الحدود الموثقة في الكود",
        "## 3. الأمان الموجود والمفقود",
        "## 4. حد المحاكاة/الحقيقي لطبقة ROS2",
        "## 5. التحقق",
    ]
