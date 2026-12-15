#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/generate" "$tmp/sweep" "$tmp/direct" "$tmp/graphs" "$tmp/log" "$tmp/count" "$tmp/test" "$tmp/sample" && rmdir "$tmp"' EXIT
cxx=${CXX:-c++}
for name in generate sweep direct
do
    "$cxx" -std=c++17 -O3 -pthread "$name.cpp" -o "$tmp/$name"
done
"$tmp/generate" 10 >"$tmp/graphs" 2>"$tmp/log"
grep '^level ' "$tmp/log" >"$tmp/count"
diff -u cover.txt "$tmp/count"
"$tmp/sweep" "$tmp/graphs" 2 10 "${JOBS:-4}" >"$tmp/test"
diff -u checks.txt "$tmp/test"
"$tmp/direct" "$tmp/graphs" >"$tmp/sample"
diff -u sample.txt "$tmp/sample"
cat "$tmp/count" "$tmp/test" "$tmp/sample"
