"""Exact static contract for pickplace/plugin/PickPlace.cc (Delta #786).
Agent 16, 2026-12-27 EET (Cairo). Static bytes only, never compile source.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/plugin/PickPlace.cc"
INCLUDES = ['#include <gz/sim/System.hh>', '#include <gz/sim/EntityComponentManager.hh>',
 '#include <gz/sim/components/Pose.hh>', '#include <gz/sim/components/Name.hh>',
 '#include <gz/sim/components/Link.hh>', '#include <gz/sim/components/LinearVelocity.hh>',
 '#include <gz/sim/components/LinearVelocityCmd.hh>', '#include <gz/sim/components/AngularVelocityCmd.hh>',
 '#include <gz/sim/components/JointVelocityCmd.hh>', '#include <gz/sim/components/JointPosition.hh>',
 '#include <gz/sim/components/JointVelocity.hh>', '#include <gz/sim/components/JointForceCmd.hh>',
 '#include <gz/sim/components/AngularVelocity.hh>', '#include <gz/sim/components/ExternalWorldWrenchCmd.hh>',
 '#include <gz/transport/Node.hh>', '#include <gz/msgs/pose_v.pb.h>',
 '#include <gz/msgs/stringmsg.pb.h>', '#include <gz/msgs/empty.pb.h>',
 '#include <gz/plugin/Register.hh>', '#include <gz/math/Pose3.hh>',
 '#include <mutex>', '#include <map>', '#include <string>', '#include <iostream>', '#include <cmath>']
DEFS = ["void Configure(", "void OnPoses(", "void OnSuction(", "void SetPose(", "void PreUpdate("]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 16131, len(b)
    assert hashlib.sha256(b).hexdigest() == "10fc917c794e09ff3b22a1ffb638444f293a65ce0f69c4175e7cc2bdc11fcedc"
    t = b.decode(); lines = t.splitlines()
    assert len(lines) == 365, len(lines)
    assert lines[0].startswith("// PickPlace system:")
    assert lines[-1] == 'GZ_ADD_PLUGIN_ALIAS(PickPlace, "PickPlace")'
    assert [l for l in lines if l.startswith("#include")] == INCLUDES
    assert "class PickPlace" in t
    pos = [t.index(d) for d in DEFS]
    assert pos == sorted(pos), pos
    assert "/delta/link_poses" in t and "/delta/suction" in t
    assert "GZ_ADD_PLUGIN(" in t

if __name__ == "__main__":
    test_contract()
    print("PASS PickPlace.cc exact contract")
