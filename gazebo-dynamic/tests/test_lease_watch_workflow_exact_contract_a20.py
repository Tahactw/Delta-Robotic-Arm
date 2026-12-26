"""Exact static contract for .github/workflows/lease-watch.yml (A20).

Whole-source size+SHA256 pin: any append/removal/rewording fails.
Static text only; never executes the workflow or calls GitHub API.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / ".github" / "workflows" / "lease-watch.yml"


def _text():
    return SRC.read_text(encoding="utf-8")


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 1053
    assert hashlib.sha256(data).hexdigest() == (
        "44e185542c26bc4a512b3b3985d663329beb4e9115a61bf54c02afe8f823fc21"
    )


def test_structured_pins():
    t = _text()
    for needle in [
        "name: lease-watch",
        "cron: '*/15 * * * *'",
        "workflow_dispatch:",
        "permissions:\n  issues: write",
        "  lease:\n    runs-on: ubuntu-latest",
        "actions/github-script@v7",
        "15*60*1000",
        "state: 'open', labels: 'status:in-progress'",
        "labels: ['handoff:reassigned']",
        "Lease expired (15m without heartbeat/commit). Leader: report last state; "
        "no silent takeover and no task swap without Taha approval.",
    ]:
        assert needle in t, needle
    assert "write-all" not in t
    assert t.count("permissions:") == 1
