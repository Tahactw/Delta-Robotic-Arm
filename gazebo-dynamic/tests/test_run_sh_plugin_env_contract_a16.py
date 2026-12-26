"""Static run.sh plugin/env contract (Delta #427). Never executes it.
Agent 16, 2026-12-26 EET (Cairo)."""
import pathlib
T=(pathlib.Path(__file__).resolve().parents[1]/"run.sh").read_text()
def test_contract():
    assert 'PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG" results' in T
    for s in ["dartsim-plugin.so","bullet-plugin.so","ogre2.so","libgz-sim8-*-system.so",
      "sed 's/^libgz-sim8-/gz-sim-/","$PLUG/lib${base}.so"]: assert s in T
    assert T.count('[ -e "$f" ]')==4
    for s in ['export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG"','export GZ_RENDERING_PLUGIN_PATH="$PLUG"',
      'export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG:$PWD/plugin"','if [ -z "$DISPLAY" ]; then',
      "Xvfb :99 -screen 0 1280x960x24","export DISPLAY=:99; sleep 1"]: assert s in T
    for bad in ["curl","wget","sudo","eval","rm -rf","| sh","| bash"]: assert bad not in T
if __name__=="__main__":
    test_contract();print("PASS run.sh contract")
