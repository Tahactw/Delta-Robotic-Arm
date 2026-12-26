"""Exact static contract for gazebo-dynamic/RUNBOOK.md (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
rewording fails. Static text only; never runs run.sh or any simulation.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "RUNBOOK.md"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 10257
    assert hashlib.sha256(data).hexdigest() == (
        "2be1192825af8bd767dd767e29213abe2ea578b9620adf08e0e31f31b33b49ad"
    )


def test_title_and_ordered_headings():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "# Runbook — تشغيل `gazebo-dynamic` بشكل موثوق"
    headings = [ln for ln in lines if ln.startswith("## ")]
    assert headings == [
        "## 1) المتطلبات",
        "## 2) فحص البيئة قبل التشغيل (Preflight)",
        "## 3) بناء الـplugin",
        "## 4) التشغيل",
        "## 5) المخرجات المتوقعة",
        "## 6) معايير النجاح: 6/6 verified",
        "## 7) تشخيص أعطال شائعة",
        "## 8) حدود صادقة (مختصر)",
    ]
