#!/bin/bash
# Usage: run.sh <genome.fna> <out.gff3> <threads>
# (POSIX sh compatible, so `sh run.sh ...` works as well.)
HERE="$(cd "$(dirname "$0")" && pwd)"
IN="$1"; OUT="$2"; THREADS="${3:-8}"
BIN="$HERE/bin/genecaller"
mkdir -p "$(dirname "$OUT")" 2>/dev/null || true
if [ ! -x "$BIN" ]; then
  sh "$HERE/build.sh" >&2 || true
fi
TAB="$(printf '\t')"
has_cds() { [ -s "$1" ] && grep -q "${TAB}CDS${TAB}" "$1"; }
if [ -x "$BIN" ]; then
  "$BIN" "$IN" "$OUT" "$THREADS" && has_cds "$OUT" && exit 0
  echo "genecaller: main run failed, retrying with safe settings" >&2
  "$BIN" "$IN" "$OUT" 1 meta=0 code=7 && has_cds "$OUT" && exit 0
fi
echo "genecaller: falling back to the ORF reporter" >&2
python3 "$HERE/fallback.py" "$IN" "$OUT"
