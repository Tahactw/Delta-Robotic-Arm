# Gazebo Harmonic runtime — env setup (verified 2026-12-22)

Ubuntu 24.04 (noble), amd64. Runtime only — no `-dev` packages installed
(the one exception is extracted ogre2 shader media, see Workarounds).

## Installed versions

| Package | Version |
|---|---|
| gz-sim8-cli / libgz-sim8 / libgz-sim8-plugins / python3-gz-sim8 | 8.16.0-1~noble (`gz sim --version` → Gazebo Sim 8.16.0) |
| libgz-physics7-bullet | 7.9.0-1~noble |
| libgz-rendering8-ogre2 | 8.3.0-1~noble |
| python3-gz-transport13 | 13.7.1-1~noble |
| python3-gz-msgs10 | 10.4.0-1~noble |
| python3-opencv | 4.6.0+dfsg-13.1ubuntu1 (`cv2.__version__` = 4.6.0) |
| xvfb | 2:21.1.12-1ubuntu1.9 (already present) |
| ffmpeg | 7:9.1-3ubuntu1+hatch1 (already present) |
| python3 / numpy / scipy / Pillow | 3.12.3 / 1.26.4 / 1.11.4 / 10.2.0 (already present) |

## Apt repo (already added on this VM)

```bash
curl -fsSL https://packages.osrfoundation.org/gazebo.gpg \
  -o /usr/share/keyrings/pkgs-osrf-archive-keyring.gpg
chmod 644 /usr/share/keyrings/pkgs-osrf-archive-keyring.gpg   # MUST be world-readable, see below
echo "deb [arch=$(dpkg --print-architecture) signed-by=/usr/share/keyrings/pkgs-osrf-archive-keyring.gpg] http://packages.osrfoundation.org/gazebo/ubuntu-stable noble main" \
  > /etc/apt/sources.list.d/gazebo-stable.list
apt-get update -o Acquire::http::Timeout=20 -o Acquire::Retries=2
DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
  gz-sim8-cli libgz-sim8 libgz-sim8-plugins libgz-physics7-bullet \
  libgz-rendering8-ogre2 python3-gz-sim8 python3-gz-transport13 \
  python3-gz-msgs10 python3-opencv
```

## Required env exports (source before every run)

The distro ships only versioned engine/system filenames
(`libgz-sim8-*-system.so.8`, `libgz-physics7-bullet-plugin.so.7`,
`libgz-rendering8-ogre2.so.8`), so unversioned symlinks must be exposed
on the plugin paths. Without them the sensors/rendering init segfaults
(verified). Same trick as `delta-robotic-arm/scripts/run_simulation.sh`.

```bash
export GZ_SIM_RESOURCE_PATH="$HOME/workspace/delta-robotic-arm/models:$HOME/workspace/delta-pickplace/models"
export SDF_PATH="$HOME/workspace/delta-robotic-arm/models"
export LIBGL_ALWAYS_SOFTWARE=1
PLUG=/tmp/delta_gz_plugins; mkdir -p "$PLUG"
for f in /usr/lib/*/gz-physics-*/engine-plugins/libgz-physics*-bullet-plugin.so.*; do
  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-physics-bullet-plugin.so"; done
for f in /usr/lib/*/gz-rendering-*/engine-plugins/libgz-rendering*-ogre2.so.*; do
  [ -e "$f" ] && ln -sf "$f" "$PLUG/libgz-rendering-ogre2.so"; done
for f in /usr/lib/*/libgz-sim8-*-system.so.*; do
  [ -e "$f" ] || continue
  base=$(basename "$f" | sed 's/^libgz-sim8-/gz-sim-/; s/\.so\..*//')
  ln -sf "$f" "$PLUG/lib${base}.so"; done
export GZ_SIM_PHYSICS_ENGINE_PATH="$PLUG"
export GZ_RENDERING_PLUGIN_PATH="$PLUG"
export GZ_SIM_SYSTEM_PLUGIN_PATH="$PLUG"
# headless display:
Xvfb :99 -screen 0 1280x960x24 & export DISPLAY=:99
```

`/tmp/delta_gz_plugins` is ephemeral — recreate the symlinks each session
(the snippet above is idempotent).

## Verified working

- `gz sdf -k ~/workspace/delta-robotic-arm/worlds/delta_world.sdf` → `Valid.`, exit 0
- Python imports: `gz.sim8` (Server/ServerConfig), `gz.transport13` (Node),
  `gz.msgs10`, `cv2` 4.6.0 — all OK
- `gz sim -s -r --iterations 200 worlds/delta_world.sdf` (Bullet + ogre2
  camera sensor, Xvfb) → exit 0
- In-process Python server (300 iterations) with a `gz.transport13` camera
  subscriber in the same process → ran, 10 camera frames received.
  Use this pattern: gz-transport UDP multicast discovery is blocked in
  this VM, so server + publishers + subscribers must share one process
  (see `delta-robotic-arm/scripts/run_inprocess.py`).

## System plugins available (73, in `/usr/lib/x86_64-linux-gnu/gz-sim-8/plugins/`)

Relevant to pick-and-place:

- ✅ Detachable joint: `gz-sim-detachable-joint-system`
  (`libgz-sim8-detachable-joint-system.so.8.16.0`; example:
  `/usr/share/gz/gz-sim8/worlds/detachable_joint.sdf`)
- ✅ Joint position controller: `gz-sim-joint-position-controller-system`
  (also `gz-sim-joint-controller-system`, `gz-sim-joint-trajectory-controller-system`,
  `gz-sim-joint-state-publisher-system`, `gz-sim-apply-joint-force-system`)
- ✅ Conveyor: no dedicated conveyor plugin — use
  `gz-sim-track-controller-system` (+ `gz-sim-tracked-vehicle-system`);
  example: `/usr/share/gz/gz-sim8/worlds/conveyor.sdf`
- ❌ Vacuum gripper: **not present** in gz-sim8 (no vacuum/gripper system
  plugin, no example world). Use detachable joint or a custom plugin.
- Physics engines: `libgz-physics7-bullet-plugin.so.7.9.0` (+ featherstone
  variant) in `/usr/lib/x86_64-linux-gnu/gz-physics-7/engine-plugins/`
- Rendering: `libgz-rendering8-ogre2.so.8.3.0` in
  `/usr/lib/x86_64-linux-gnu/gz-rendering-8/engine-plugins/` (ogre1 not installed)

Full system list: gz-sim-ackermann-steering-system, gz-sim-acoustic-comms-system,
gz-sim-advanced-lift-drag-system, gz-sim-air-pressure-system, gz-sim-air-speed-system,
gz-sim-altimeter-system, gz-sim-apply-joint-force-system, gz-sim-apply-link-wrench-system,
gz-sim-breadcrumbs-system, gz-sim-buoyancy-engine-system, gz-sim-buoyancy-system,
gz-sim-camera-video-recorder-system, gz-sim-collada-world-exporter-system,
gz-sim-comms-endpoint-system, gz-sim-contact-system, gz-sim-cpu-lidar-system,
gz-sim-detachable-joint-system, gz-sim-diff-drive-system, gz-sim-dvl-system,
gz-sim-elevator-system, gz-sim-entity-semantics-system, gz-sim-environment-preload-system,
gz-sim-environmental-sensor-system, gz-sim-follow-actor-system, gz-sim-forcetorque-system,
gz-sim-hydrodynamics-system, gz-sim-imu-system, gz-sim-joint-controller-system,
gz-sim-joint-position-controller-system, gz-sim-joint-state-publisher-system,
gz-sim-joint-trajectory-controller-system, gz-sim-kinetic-energy-monitor-system,
gz-sim-label-system, gz-sim-lens-flare-system, gz-sim-lift-drag-system,
gz-sim-lighter_than_air_dynamics-system, gz-sim-linearbatteryplugin-system,
gz-sim-log-system, gz-sim-log-video-recorder-system, gz-sim-logical-camera-system,
gz-sim-logicalaudiosensorplugin-system, gz-sim-magnetometer-system,
gz-sim-mecanum-drive-system, gz-sim-model-photo-shoot-system,
gz-sim-multicopter-control-system, gz-sim-multicopter-motor-model-system,
gz-sim-navsat-system, gz-sim-odometry-publisher-system, gz-sim-opticaltactileplugin-system,
gz-sim-particle-emitter-system, gz-sim-perfect-comms-system, gz-sim-performer-detector-system,
gz-sim-physics-system, gz-sim-pose-publisher-system, gz-sim-python-system-loader-system,
gz-sim-rf-comms-system, gz-sim-scene-broadcaster-system, gz-sim-sensors-system,
gz-sim-shader-param-system, gz-sim-spacecraft-thruster-model-system,
gz-sim-thermal-sensor-system, gz-sim-thermal-system, gz-sim-thruster-system,
gz-sim-timeline-publisher-system, gz-sim-touchplugin-system, gz-sim-track-controller-system,
gz-sim-tracked-vehicle-system, gz-sim-trajectory-follower-system,
gz-sim-triggered-publisher-system, gz-sim-user-commands-system,
gz-sim-velocity-control-system, gz-sim-wheel-slip-system, gz-sim-wind-effects-system

Note: compiling a custom C++ system plugin (e.g. `plugin/PickPlace.cc`,
which includes `gz/sim/System.hh` etc.) needs `-dev` headers
(`libgz-sim8-dev` etc.), which were deliberately NOT installed per the
runtime-only instruction. Say the word if they should be added.

## Workarounds applied on this VM

1. **OSRF keyring permissions**: the downloaded keyring was mode 660
   root:root, so apt's `_apt` user could not read it →
   `NO_PUBKEY 67170598AF249743` and the OSRF repo silently failed.
   Fixed with `chmod 644`. (This, plus #2, was the "hung apt-get update".)
2. **Dead Ubuntu mirror**: `/etc/apt/sources.list.d/ubuntu.sources` listed
   `http://mirror.cogentco.com/pub/linux/ubuntu` alongside azure; it hangs
   (Ign after long timeouts). Removed cogentco, kept
   `http://azure.archive.ubuntu.com/ubuntu` only (backup of original at
   `/tmp/ubuntu.sources.bak`). Full `apt-get update` then takes ~20 s.
   Always pass `-o Acquire::http::Timeout=20 -o Acquire::Retries=2`.
   Warning: a targeted `apt-get update -o Dir::Etc::sourcelist=...` purges
   the other repos' package lists — don't do that; just run full update.
3. **ogre2 shader media missing from runtime packages**: engine looks for
   `/usr/share/gz/gz-rendering8/ogre2/src/media/Hlms/Unlit/GLSL`, which
   ships only in `libgz-rendering8-ogre2-dev` (at `ogre2/media/...`).
   Without it: OGRE FileNotFoundException then segfault in Sensors.
   Fix applied (no -dev install): `apt-get download
   libgz-rendering8-ogre2-dev`, extracted only
   `usr/share/gz/gz-rendering8/ogre2/media` (4.6 MB) into
   `/usr/share/gz/gz-rendering8/ogre2/media`, plus symlink
   `/usr/share/gz/gz-rendering8/ogre2/src/media -> ../media`.
   ⚠️ This lives outside dpkg — a VM/rootfs rebuild loses it; redo the
   extraction if rendering segfaults with the Hlms FileNotFound error.
4. **Plugin filename symlinks** + **in-process transport** — see exports
   above. Both are required, not optional, on this VM.
