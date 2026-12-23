#!/bin/sh
# Compiles the battery engine to WebAssembly for the project page.
# Usage: tools/build_web.sh <output folder>
set -e
cd "$(dirname "$0")/.."
emcc -O3 -std=c++17 -ffp-contract=off -Iengine/include engine/apps/live_web.cpp engine/src/chemistry.cpp engine/src/pack.cpp \
  -s MODULARIZE=1 -s EXPORT_NAME=BatteryEngine -s ALLOW_MEMORY_GROWTH=1 -s FILESYSTEM=0 -s DYNAMIC_EXECUTION=0 -s ENVIRONMENT=web,worker,node \
  -s EXPORTED_FUNCTIONS=_live_create,_live_short,_live_advance,_live_settled,_live_look,_live_pair \
  -s EXPORTED_RUNTIME_METHODS=HEAPF32 -o "$1/battery-engine.js"
ls -la "$1"/battery-engine.*
