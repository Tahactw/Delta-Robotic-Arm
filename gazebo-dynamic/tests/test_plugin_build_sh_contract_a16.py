"""Static build.sh contract (Delta #421). Never executes it.
Agent 16, 2026-12-26 EET (Cairo)."""
import pathlib
T=(pathlib.Path(__file__).resolve().parents[1]/"plugin"/"build.sh").read_text()
def test_contract():
    for s in ["#!/bin/bash","set -e",'cd "$(dirname "$0")"',"pkg-config --exists gz-sim8",
      "g++ -O2 -shared -fPIC -std=c++17 DeltaControl.cc -o libDeltaControl.so",
      "gz-sim8 gz-transport13 gz-msgs10 gz-plugin2 gz-math7","/tmp/gzdev/root/usr/include/gz/*/",
      "-L/tmp/gzdev/lib","-lgz-common5 -lsdformat14 -lprotobuf -ltinyxml2","echo built libDeltaControl.so"]: assert s in T
    assert T.count("g++ -O2 -shared -fPIC -std=c++17 DeltaControl.cc -o libDeltaControl.so") == 2
    for s in ["-lgz-sim8 -lgz-transport13 -lgz-msgs10 -lgz-plugin2 -lgz-math7",
      "-I/tmp/gzdev/root/usr/include","INC=$(for d in /tmp/gzdev/root/usr/include/gz/*/; do echo -I$d; done)"]: assert s in T
    for bad in ["curl","wget","sudo","eval","rm -rf","chmod 777","| sh","| bash"]: assert bad not in T
if __name__=="__main__":
    test_contract();print("PASS build.sh contract")
