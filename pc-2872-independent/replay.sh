#!/bin/sh
# Run from this directory. Require a fresh directory so existing data stay intact.
set -eu
dest=$1
mkdir "$dest"
CXX=${CXX:-clang++}
build() {
    "$CXX" -std=c++20 -O3 -Wall -Wextra -Werror -ffp-model=strict -ffp-contract=off "$1" -o "$2"
}
build check.cpp "$dest/cert"
build probe.cpp "$dest/probe"
"$dest/cert" "$dest/a.txt" 10 72 26 > "$dest/out-a.txt"
"$dest/cert" "$dest/b.txt" 12 89 31 > "$dest/out-b.txt"
python3 -IB audit.py "$dest/a.txt" "$dest/b.txt" > "$dest/audit.txt"
python3 -IB diagnostics.py "$dest/probe" > "$dest/diagnostics.txt"
cat "$dest/audit.txt" "$dest/diagnostics.txt"
for k in a b; do
    cmp "$dest/$k.txt" "cover-$k.txt"
    cmp "$dest/out-$k.txt" "results-$k.txt"
done
cmp "$dest/audit.txt" audit.txt
cmp "$dest/diagnostics.txt" diagnostics.txt
echo "PASS both full runs reproduced the recorded files byte for byte"
