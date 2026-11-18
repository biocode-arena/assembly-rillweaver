#!/usr/bin/env bash
set -euo pipefail
tool_dir=$(cd -- "$(dirname -- "$0")" && pwd)
g++ -std=c++17 -O3 -march=native -fopenmp -DNDEBUG -Wall -Wextra "$tool_dir/assembler.cpp" -o "${1:-$tool_dir/rillweaver}" -l:libz.so.1
