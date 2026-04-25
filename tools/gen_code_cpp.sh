#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR=$(cd "$(dirname "$0")/.." && pwd)
OUT=${1:-"$ROOT_DIR/code.cpp"}

{
  echo "// Generated single-file submission: code.cpp"
  # Header already lists allowed standard headers; include them directly from header content
  sed -e 's/^#pragma once$//g' -e 's/^#ifndef SJTU_BIGINTEGER$//g' -e 's/^#define SJTU_BIGINTEGER$//g' -e 's/^#endif$//g' "$ROOT_DIR/src/include/int2048.h"
  echo ""
  sed -E 's/^#include \"(.*)?int2048.h\"//g' "$ROOT_DIR/src/int2048.cpp"
} > "$OUT"

echo "Wrote $OUT"
