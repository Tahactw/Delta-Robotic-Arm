"""Exact static contract for .github/workflows/ci.yml (A20).

Whole-source size+SHA256 pin: any append/removal/rewording fails.
Static text only; never executes the workflow or its commands.
"""
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / ".github" / "workflows" / "ci.yml"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 2043
    assert hashlib.sha256(data).hexdigest() == (
        "296a9c67f5d92ce18872c2d35dc360228d91e4a21f91fd19b040f6dcb05cc756"
    )


def test_structured_pins():
    t = SRC.read_text(encoding="utf-8")
    for needle in [
        "name: CI",
        "pull_request:\n    branches: [main]",
        "push:\n    branches: [main]",
        "permissions:\n  contents: read",
        "group: ci-${{ github.ref }}",
        "cancel-in-progress: true",
        "actions/checkout@v4",
        "actions/setup-python@v5",
        'python-version: "3.12"',
        "pip install ruff",
        "ruff check --select E9,F63,F7,F82 gazebo-dynamic pickplace scripts",
        "pip install numpy opencv-python-headless",
        "python -m unittest discover -s gazebo-dynamic/tests -v",
        "python -m unittest discover -s pickplace/tests -v",
        "python -m unittest discover -s ros2/tests -v",
        "python -m compileall -q gazebo-dynamic pickplace scripts",
        "bash -n",
        "Validate structured model/config files",
        "structured files valid",
        "needs: [lint, test, build]",
        "if: always()",
        'test "${{ needs.lint.result }}" = success',
        'test "${{ needs.test.result }}" = success',
        'test "${{ needs.build.result }}" = success',
    ]:
        assert needle in t, needle
    for job in ["lint", "test", "build", "gate"]:
        assert f"  {job}:\n    name: {job}\n    runs-on: ubuntu-latest" in t
