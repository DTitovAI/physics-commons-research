#!/bin/sh
set -eu
# Run in the enclosing directory, beside the original graph files.
CXX=${CXX:-clang++}
THREADS=${THREADS:-6}
shasum -a 256 -c scientific.sha256
python3 -B margin/witness.py | cmp - margin/witness.txt
printf '%s\n' "Witness agrees."
count=$(mktemp ./margin/count.XXXXXX)
testlines=$(mktemp ./margin/check.XXXXXX)
"$CXX" -O3 -std=c++17 margin/count.cpp -o "$count"
"$CXX" -O3 -std=c++17 -pthread margin/check.cpp -o "$testlines"
"$count"
record=$(mktemp ./margin/result.XXXXXX)
"$testlines" "$THREADS" > "$record"
cmp "$record" margin/check.txt
cat "$record"
printf '%s\n' "Supplementary checks agree."
