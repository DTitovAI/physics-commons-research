#!/bin/sh
# Work on temporary copies. Source files and the saved run stay read-only.
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
CXX=${CXX:-c++}
JOBS=${JOBS:-2}
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$PYTHON" -c 'import sys, numpy; assert sys.version_info >= (3, 10) and sys.flags.optimize == 0'
work=$(mktemp -d)
trap '"$PYTHON" -I -c "import shutil, sys; shutil.rmtree(sys.argv[1])" "$work"' EXIT
cp basis.cpp bridge.cpp bridge_main.inc *.py *.json "$work/"
cd "$work"
"$CXX" -O3 -std=c++17 basis.cpp -o basis
./basis
"$PYTHON" -B proofcheck3.py
"$PYTHON" -B source.py
"$CXX" -O3 -std=c++17 -pthread -fsanitize=signed-integer-overflow -fno-sanitize-recover=all bridge.cpp -o bridge
./bridge "$JOBS" > bridge.log
awk '{reps+=$4; pairs+=$6; ties+=$8; hits+=$10; outside+=$12} END {
    print "state pairs",NR,"frames",reps,"mergers",pairs,"ties",ties,"gains",hits,"outside",outside
    if (NR != 21 || pairs != 1372258944 || reps != 680684 || ties || hits || outside) exit 1
}' bridge.log
"$PYTHON" -B separate.py
"$PYTHON" -B independent.py
"$PYTHON" -B tamper.py
