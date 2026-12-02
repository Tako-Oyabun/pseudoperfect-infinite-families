#!/bin/sh
# Re-run every independent check of the AM005 expertise.
# Requirements: Python 3 with NumPy; run sequentially, with several GiB of RAM.
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-"$HERE/../results"}
mkdir -p "$OUT"
python3 -I -c "import sys, numpy; print('python', sys.version.split()[0], '| numpy', numpy.__version__)" > "$OUT/environment.txt"
python3 -I "$HERE/verify_families.py" "$OUT" || exit $?
python3 -I "$HERE/test_theorem2_small.py" "$OUT" > "$OUT/test_theorem2_small.log" 2>&1 || { status=$?; cat "$OUT/test_theorem2_small.log"; exit "$status"; }
cat "$OUT/test_theorem2_small.log"
python3 -I "$HERE/search_space_size.py" "$OUT" > "$OUT/search_space_size.log" 2>&1 || { status=$?; cat "$OUT/search_space_size.log"; exit "$status"; }
cat "$OUT/search_space_size.log"
