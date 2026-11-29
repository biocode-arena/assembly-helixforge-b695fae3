#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
g++ -O3 -DNDEBUG -std=c++17 -pthread -march=native \
    "$here/helixforge.cpp" -o "$here/helixforge"
