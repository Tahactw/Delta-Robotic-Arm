#!/usr/bin/env python3
"""Static checks for issue #8 visuals (no Gazebo needed).
Run: python3 tests/test_visuals.py  (from gazebo-dynamic/)"""
import os, sys, xml.etree.ElementTree as ET
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import gen_world

root = ET.fromstring(gen_world.world(7, 6))
def findall(tag): return root.iter(tag)

# cameras: main + vision + close-up
topics = {e.text for e in findall("topic")}
assert {"/main_cam", "/vision_cam", "/closeup_cam"} <= topics, topics

# studio backdrop exists and is visual-only (no collision anywhere in it)
studio = [m for m in findall("model") if m.get("name") == "studio"]
assert len(studio) == 1 and studio[0].find(".//collision") is None

# dynamics invariants: torque cap, masses, plugin unchanged
efforts = [e.text for e in findall("effort")]
assert efforts and all(e == "1.40" for e in efforts), efforts
assert any("DeltaControl" in (p.get("filename") or "") for p in findall("plugin"))
masses = sorted(float(e.text) for e in findall("mass"))
assert 0.05 in masses and 0.112 in masses and 0.019 in masses, masses

# real-colour visuals present
sdf = gen_world.world(7, 6)
for name in ("plate_top", "plate_under", "shaft_support", "disc_top", "disc_under"):
    assert f'name="{name}"' in sdf, name

# HUD fields in main.py
main_src = open(os.path.join(os.path.dirname(__file__), "..", "scripts", "main.py")).read()
for needle in ("torque max", "closure err", "1.40 N.m", "closeup_cam",
               "verified = final poses", "DELTA ROBOT"):
    assert needle in main_src, needle
# PBR realism (#59): every material carries metalness+roughness in [0,1],
# metals are metal, cubes stay glossy plastic (vision colours unchanged)
mets=[float(e.text) for e in findall("metalness")]; rgh=[float(e.text) for e in findall("roughness")]
assert mets and len(mets)==len(rgh) and all(0<=x<=1 for x in mets+rgh)
assert max(mets)>=0.8 and min(mets)==0.0, mets
print("test_visuals: all checks passed")
