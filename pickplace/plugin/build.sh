#!/usr/bin/env bash
# Build libPickPlace.so. Headers come from -dev .debs extracted to
# /tmp/gzdev/root (libgz-sim8-dev cannot be installed directly on this
# VM: broken hatch-version deps; see ENV.md). Recreate with:
#   mkdir -p /tmp/gzdev && cd /tmp/gzdev
#   apt-get download libgz-sim8-dev libgz-transport13-core-dev \
#     libgz-transport13-parameters-dev libgz-msgs10-dev \
#     libgz-plugin2-dev libgz-math7-dev libgz-common5-core-dev \
#     libgz-common5-events-dev libgz-common5-profiler-dev \
#     libgz-utils2-dev libsdformat14-dev libprotobuf-dev \
#     libtinyxml2-dev libgz-rendering8-ogre2-dev
#   mkdir -p root; for d in *.deb; do dpkg-deb -x "$d" root; done
set -euo pipefail
cd "$(dirname "$0")"
INC=/usr/include
[ -d "$INC/gz/sim8" ] || INC=/tmp/gzdev/root/usr/include
g++ -std=c++17 -O2 -fPIC -shared \
  -I"$INC" -I"$INC/gz/sim8" -I"$INC/gz/transport13" -I"$INC/gz/msgs10" \
  -I"$INC/gz/plugin2" -I"$INC/gz/math7" -I"$INC/gz/common5" \
  -I"$INC/gz/utils2" -I"$INC/gz/sdformat14" \
  PickPlace.cc -o libPickPlace.so \
  /usr/lib/x86_64-linux-gnu/libgz-sim8.so.8 \
  /usr/lib/x86_64-linux-gnu/libgz-transport13.so.13 \
  /usr/lib/x86_64-linux-gnu/libgz-msgs10.so.10 \
  /usr/lib/x86_64-linux-gnu/libgz-math7.so.7 \
  /usr/lib/x86_64-linux-gnu/libgz-plugin2.so.2 \
  /usr/lib/x86_64-linux-gnu/libsdformat14.so.14
echo "built plugin/libPickPlace.so"
