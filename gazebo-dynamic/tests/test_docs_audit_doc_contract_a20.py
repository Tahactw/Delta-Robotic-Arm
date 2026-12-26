"""Static contract for gazebo-dynamic/DOCS_AUDIT.md dated audit (#432).

Text assertions only; never execute run.sh/build.sh/gz/scripts.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic/DOCS_AUDIT.md"


def _t():
    return DOC.read_text(encoding="utf-8")


def test_dated_snapshot_bound():
    t = _t()
    assert "Issue #28" in t
    assert "Agent 15 · 2026-12-24 (Cairo)" in t
    assert "قراءة نصية فقط" in t  # text-only audit
    for blob in ["8bd43eaa", "9135395b", "cc9e18da"]:
        assert blob in t, blob


def test_consistent_defaults():
    t = _t()
    for s in ["SEED=7", "CUBES=6", "BELT=0.10", "SEED=42", "BELT=0.08",
              "scripts/main.py"]:
        assert s in t, s


def test_findings_bound():
    t = _t()
    for s in ["libgz-sim8-dev", "g++", "pkg-config", "gz-transport13",
              "gz-msgs10", "gz-plugin2", "gz-math7", "/tmp/gzdev",
              "python3", "gz sdf -k", "ffmpeg", "1280x960x24",
              "/tmp/delta_gz_plugins", "LIBGL_ALWAYS_SOFTWARE=1",
              "H.264", "yuv420p", "faststart"]:
        assert s in t, s


def test_no_upgraded_wording():
    low = _t().lower()
    for phrase in ["all findings fixed", "audit is current",
                   "corrections applied", "simulation verified by this audit",
                   "findings fixed", "now current", "verified by this audit"]:
        assert phrase not in low, phrase
