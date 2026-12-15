#!/bin/sh
set -eu
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
CXX=${CXX:-clang++}
JOBS=${JOBS:-4}
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" -c 'import sys,numpy;assert sys.flags.optimize==0 and sys.version_info>=(3,10)'
d=$(mktemp -d)
trap '"$PYTHON" -I -c "import shutil,sys;shutil.rmtree(sys.argv[1])" "$d"' EXIT
cp *.py *.cpp *.h *.json witness.txt "$d"/
cd "$d"
case "$(uname -m)" in
 arm64|aarch64) arch=-mcpu=native ;;
 *) arch=-march=native ;;
esac
build() {
 "$CXX" -O3 -std=c++17 "$arch" -ffp-contract=off -pthread "$1.cpp" -o "$1"
}
build basis
./basis
"$PYTHON" -B proofcheck3.py
"$PYTHON" -B check.py
"$PYTHON" -B verify6.py
"$PYTHON" -B five.py
"$PYTHON" -B graph.py
"$PYTHON" -B beyond.py
build audit
./audit
"$PYTHON" -B costs.py
build vertices
./vertices
build orbits
./orbits >orbits.txt 2>orbits.err
tail -1 orbits.txt
"$PYTHON" -B seven.py
build seven
./seven
"$PYTHON" -B matrix7.py
if [ "${QUICK:-0}" = 1 ]; then
  echo "Short checks only. Main enumeration omitted."
  exit 0
fi
build main
build pending
rc=0
./main "$JOBS" >run.log || rc=$?
cat run.log
if [ "$rc" != 0 ] && [ "$rc" != 2 ]; then exit "$rc"; fi
./pending <unresolved.txt >pending.txt
"$PYTHON" -B certificates.py
"$PYTHON" -B matrix.py
echo "Complete."

