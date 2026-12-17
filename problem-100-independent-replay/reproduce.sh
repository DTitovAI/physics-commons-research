#!/bin/sh
set -eu
# Run from the directory containing the sources. No access to any outside data.
# Each invocation gets a fresh local subdirectory.
build=$(mktemp -d ./rebuild.XXXXXX)
CXX=${CXX:-clang++}
threads=${THREADS:-6}
for name in cover mass verify direct count_filter
do
    "$CXX" -std=c++17 -O3 -pthread "$name.cpp" -o "$build/$name"
done
cd "$build"
./cover 9 > generation.txt
cat generation.txt
shasum -a 256 -c ../covers.sha256
./mass > mass.txt
cat mass.txt
./direct > direct.txt
cat direct.txt
./count_filter > filter.txt
cat filter.txt
./verify "$threads" > validation.txt
cat validation.txt
for name in mass.txt direct.txt validation.txt aut2.txt aut3.txt aut4.txt aut5.txt aut6.txt aut7.txt aut8.txt aut9.txt
do
    cmp "$name" "../$name"
done
printf '%s\n' "All regenerated checks agree."
