"""Static contract for octave-pid-b/06-octave-runtime-A15.md (#381).

Read-only, no Octave execution, no simulation.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "octave-pid-b/06-octave-runtime-A15.md"


def _text():
    return DOC.read_text(encoding="utf-8")


def test_install_route_documented():
    t = _text()
    assert "GNU Octave, version 8.4.0" in t
    assert "/usr/bin/octave" in t
    assert "apt-get install" in t and "--no-install-recommends octave" in t


def test_leader_evidence_cited():
    t = _text()
    assert "8097873181" in t
    assert "3539 bytes" in t          # pid_compare.json
    assert "2,041 bytes" in t         # A16 script
    assert "exit 0" in t and "4 bench cases" in t


def test_a15_own_run_not_measured_bound():
    t = _text().lower()
    assert "run itself is `not-measured` from agent 15" in t
    assert "own run remains not-measured pending user execution go-ahead" in t
    # bound must not be upgraded to a measured claim
    assert "agent 15 own run measured" not in t
    assert "run itself is measured" not in t
