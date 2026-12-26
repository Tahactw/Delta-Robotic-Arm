"""Exact static contract for .github/workflows/queue.yml (Delta #504).
Agent 16, 2026-12-27 EET (Cairo). Static text only; never executes workflow/script.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / ".github/workflows/queue.yml"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 2512, len(b)
    assert hashlib.sha256(b).hexdigest() == "b83a7b8545e270e785b299309f6d2514b5ead795c66719d9f545279bb02a633e"
    t = b.decode()
    for s in [
        "name: Queue",
        "types: [opened, reopened, ready_for_review, closed]",
        "types: [labeled]",
        "contents: read", "issues: write", "pull-requests: write",
        "queue:", "runs-on: ubuntu-latest", "actions/github-script@v7",
        "setLabels(pr.number, ['status:review'], ['status:in-progress'])",
        "else if (pr.merged)",
        "setLabels(pr.number, [], ['status:review'])",
        "labels:'status:blocked'",
        r"matchAll(/blocked-by\s+#(\d+)/gi)",
        "if (b.data.state !== 'closed') ready = false;",
        "if (ready) {",
        "setLabels(issue.number, ['status:ready'], ['status:blocked'])",
        "Dependencies merged/closed. This issue is now `status:ready` in the pull queue. — Queue",
        "context.payload.label?.name === 'status:ready'",
        "In the pull queue: first idle agent claims via leader ticket, then switches to `status:in-progress` and signs the claim. — Queue",
    ]:
        assert s in t, s

if __name__ == "__main__":
    test_contract()
    print("PASS queue workflow exact contract")
