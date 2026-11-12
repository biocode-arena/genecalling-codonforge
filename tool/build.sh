#!/bin/bash
# Compile the gene finder; the binary goes to bin/ inside this directory.
# (POSIX sh compatible, so `sh build.sh` works as well.)
HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$HERE/bin"
SRC="$HERE/src/genecaller.cpp"
OUT="$HERE/bin/genecaller"
for CXX in "${CXX:-g++}" g++ c++ clang++; do
  command -v "$CXX" >/dev/null 2>&1 || continue
  if "$CXX" -O3 -std=c++17 -pthread -o "$OUT" "$SRC"; then
    exit 0
  fi
  if "$CXX" -O2 -std=c++17 -pthread -o "$OUT" "$SRC"; then
    exit 0
  fi
done
echo "build.sh: no working C++17 compiler found" >&2
exit 1
