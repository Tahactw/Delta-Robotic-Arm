"""Static run.sh plugin/env contract (Delta #427). Never executes it.
Agent 16, 2026-12-26 EET (Cairo)."""
import pathlib
T=(pathlib.Path(__file__).resolve().parents[1]/"run.sh").read_text()
def test_contract():
    assert 'PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG" results' in T
    for s in ["dartsim-plugin.so","bullet-plugin.so","ogre2.so","libgz-sim8-*-system.so",
      "sed 's/^libgz-sim8-/gz-sim-/","$PLUG/lib${base}.so"]: assert s in T
    for s in ["for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-dartsim-plugin.so.*; do",
      'ln -sf "$f" "$PLUG/libgz-physics-dartsim-plugin.so"',
      "for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-bullet-plugin.so.*; do",
      'ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"',
      "for f in /usr/lib/*/gz-rendering-*/engine-plugins/libgz-rendering*-ogre2.so.*; do",
      'ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"',
      "for f in /usr/lib/*/libgz-sim8-*-system.so.*; do",
      '[ -e "$f" ] || continue',"s/\\.so\\..*//",'ln -sf "$f" "$PLUG/lib${base}.so"']: assert s in T
    for s in ['[ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-dartsim-plugin.so"; done',
      '[ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"; done',
      '[ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"; done',
      'base=$(basename "$f" | sed', 'ln -sf "$f" "$PLUG/lib${base}.so"; done']: assert s in T
    assert 'base=$(basename "$f" | sed \'s/^libgz-sim8-/gz-sim-/; s/\\.so\\..*//\')' in T
    assert T.count('[ -e "$f" ]')==4
    for s in ['export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG"','export GZ_RENDERING_PLUGIN_PATH="$PLUG"',
      'export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG:$PWD/plugin"','if [ -z "$DISPLAY" ]; then',
      "Xvfb :99 -screen 0 1280x960x24","export DISPLAY=:99; sleep 1"]: assert s in T
    for bad in ["curl","wget","sudo","eval","rm -rf","| sh","| bash"]: assert bad not in T
if __name__=="__main__":
    test_contract();print("PASS run.sh contract")
