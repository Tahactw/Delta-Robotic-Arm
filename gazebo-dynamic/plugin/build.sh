#!/bin/bash
# Build DeltaControl plugin. Normal case: libgz-sim8-dev installed.
# Fallback (broken -dev deps on this VM): headers extracted to /tmp/gzdev.
set -e
cd "$(dirname "$0")"
if pkg-config --exists gz-sim8 2>/dev/null; then
  g++ -O2 -shared -fPIC -std=c++17 DeltaControl.cc -o libDeltaControl.so \
    $(pkg-config --cflags --libs gz-sim8 gz-transport13 gz-msgs10 gz-plugin2 gz-math7)
else
  INC=$(for d in /tmp/gzdev/root/usr/include/gz/*/; do echo -I$d; done)
  g++ -O2 -shared -fPIC -std=c++17 DeltaControl.cc -o libDeltaControl.so \
    $INC -I/tmp/gzdev/root/usr/include -L/tmp/gzdev/lib \
    -lgz-sim8 -lgz-transport13 -lgz-msgs10 -lgz-plugin2 -lgz-math7 \
    -lgz-common5 -lsdformat14 -lprotobuf -ltinyxml2
fi
echo built libDeltaControl.so
