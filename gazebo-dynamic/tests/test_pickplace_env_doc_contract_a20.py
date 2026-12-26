"""Static contract for pickplace/ENV.md dated runtime record (#402).

Text assertions only. Never import/run Gazebo or ENV snippets.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "pickplace/ENV.md"


def _t():
    return DOC.read_text(encoding="utf-8")


def test_header_dated_runtime_only_bound():
    t = _t()
    assert "verified 2026-12-22" in t
    assert "Ubuntu 24.04 (noble), amd64. Runtime only" in t
    assert "no `-dev` packages installed" in t
    assert "exception is extracted ogre2 shader media" in t


def test_versions_table():
    t = _t()
    for v in ["8.16.0-1~noble", "7.9.0-1~noble", "8.3.0-1~noble",
              "13.7.1-1~noble", "10.4.0-1~noble", "4.6.0"]:
        assert v in t, v


def test_exports_and_ephemeral_plugins():
    t = _t()
    for s in ["GZ_SIM_PHYSICS_ENGINE_PATH", "LIBGL_ALWAYS_SOFTWARE=1",
              "Xvfb :99", "1280x960x24", "/tmp/delta_gz_plugins",
              "ephemeral"]:
        assert s in t, s


def test_verified_working_and_plugin_bounds():
    t = _t()
    assert "--iterations 200" in t and "exit 0" in t
    assert "300 iterations" in t
    assert "UDP multicast discovery is blocked" in t
    assert "System plugins available (73" in t
    assert "Vacuum gripper: **not present** in gz-sim8" in t
    assert "Vacuum gripper: **present**" not in t


def test_workaround_bounds():
    t = _t()
    assert "chmod 644" in t
    assert "Removed cogentco, kept" in t
    assert "extracted only" in t
