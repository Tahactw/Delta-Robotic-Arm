"""Exact static contract for pickplace/plugin/build.sh (Delta #802).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never execute source.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/plugin/build.sh"
ORDERED = ["set -euo pipefail", 'cd "$(dirname "$0")"', "INC=/usr/include",
 "INC=/tmp/gzdev/root/usr/include", "g++ -std=c++17 -O2 -fPIC -shared",
 '-I"$INC/gz/sim8"', "gz/transport13", "gz/msgs10", "gz/plugin2", "gz/math7",
 "gz/common5", "gz/utils2", "gz/sdformat14", "PickPlace.cc -o libPickPlace.so",
 "libgz-sim8.so.8", "libgz-transport13.so.13", "libgz-msgs10.so.10",
 "libgz-math7.so.7", "libgz-plugin2.so.2", "libsdformat14.so.14"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 1376, len(b)
    assert hashlib.sha256(b).hexdigest() == "dfc6a0b08611a609ec06cff5b8c1f8103004e8f0888465f124d2cdf84bac9509"
    t = b.decode(); lines = t.splitlines()
    assert len(lines) == 28, len(lines)
    assert lines[0] == "#!/usr/bin/env bash"
    assert lines[-1] == 'echo "built plugin/libPickPlace.so"'
    pos = [t.index(s) for s in ORDERED]
    assert pos == sorted(pos), pos

if __name__ == "__main__":
    test_contract()
    print("PASS pickplace build.sh exact contract")
