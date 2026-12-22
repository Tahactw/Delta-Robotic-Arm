#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export GZ_SIM_RESOURCE_PATH="$PWD/models"
export SDF_PATH="$PWD/models"
export LIBGL_ALWAYS_SOFTWARE=1
PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG"
for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-bullet-plugin.so.*; do
  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"; done
for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-dartsim-plugin.so.*; do
  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-dartsim-plugin.so"; done
for f in /usr/lib/*/gz-rendering-*/engine-plugins/libgz-rendering*-ogre2.so.*; do
  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"; done
for f in /usr/lib/*/libgz-sim8-*-system.so.*; do
  [ -e "$f" ] || continue
  base=$(basename "$f" | sed 's/^libgz-sim8-/gz-sim-/; s/\.so\..*//')
  ln -sf "$f" "$PLUG/lib${base}.so"; done
ln -sf "$PWD/plugin/libPickPlace.so" "$PLUG/libPickPlace.so"
export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG"
export GZ_RENDERING_PLUGIN_PATH="$PLUG"
export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG"
python3 scripts/gen_world.py
gz sdf -k worlds/pickplace.sdf
if [ -z "${DISPLAY:-}" ]; then
  Xvfb :99 -screen 0 1280x960x24 2>/dev/null &
  XVFB_PID=$!
  export DISPLAY=:99
  trap 'kill $XVFB_PID 2>/dev/null || true' EXIT
  sleep 1
fi
timeout 1500 python3 scripts/main.py
python3 scripts/compose_video.py
ffmpeg -y -v error -framerate 30 -pattern_type glob \
  -i "frames/composed/f*.png" -c:v libx264 -pix_fmt yuv420p -r 30 \
  "$PWD/delta_pickplace.mp4"
echo "video: $PWD/delta_pickplace.mp4"
