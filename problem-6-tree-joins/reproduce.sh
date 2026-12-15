#!/bin/sh
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
CXX=${CXX:-c++}
JOBS=${JOBS:-2}
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" -c 'import sys,numpy;assert sys.flags.optimize==0 and sys.version_info>=(3,10)'
d=$(mktemp -d)
trap '"$PYTHON" -I -c "import shutil,sys;shutil.rmtree(sys.argv[1])" "$d"' EXIT
cp *.cpp *.py *.inc *.json "$d"/
cd "$d"
"$CXX" -O3 -std=c++17 basis.cpp -o basis
./basis
"$PYTHON" -B proofcheck3.py
"$PYTHON" -B check.py
"$PYTHON" -B direct.py
"$PYTHON" -B graph.py
"$CXX" -O3 -std=c++17 -pthread -fsanitize=signed-integer-overflow -fno-sanitize-recover=all bridge.cpp -o bridge
./bridge "$JOBS" > frames.log
awk '{f+=$4;n+=$6;t+=$8;g+=$10;o+=$12} END {
 print "state pairs",NR,"frames",f,"tests",n,"ties",t,"gains",g,"outside",o
 if(NR!=28||f!=1071052||n!=2159240832||t||g||o)exit 1
}' frames.log
"$PYTHON" -B independent.py
"$PYTHON" -B five.py
