"""Rebuild and check every parameter layer. No network or third-party Python modules."""
from fractions import Fraction as Q
from pathlib import Path
import subprocess as sp
import tempfile, re, os
from concurrent.futures import ThreadPoolExecutor
from itertools import chain

def coverage():
    lo, hi = Q(1,2048), Q(1,15)
    prev = None
    for j in range(1,37):
        m, step = 10-j%5, Q(1,2**(7+j//5))
        if prev is None:
            assert m*step >= hi
        else:
            assert prev == m*step
        prev = (m-1)*step
    assert prev == lo and (1-lo)/(1+lo) == Q(2047,2049)
    assert Q(423,1024) < Q(414,1000) < Q(768,1000) < Q(793,1024)
    assert Q(880,1024) < Q(86,100) < Q(961,1000) < Q(988,1024)
    assert Q(512,1024) == Q(1,2) and Q(672,1024) == Q(21,32)
    assert Q(942,1024) < Q(92,100)
    return sum(not (u>=512 and u+37<=672 and v+18<=942)
               for u in range(423,793,37) for v in range(880,988,18))

def verify(text, start, stop):
    found = []
    for line in text.splitlines():
        m = re.fullmatch(r"layer (\d+) boxes (\d+) total (\d+) bad 0",line)
        assert m,line
        layer,count,total = map(int,m.groups())
        assert layer == start+len(found) and count >= roots
        assert (count-roots)%2==0
        found.append(count)
        assert total == sum(found)
    assert len(found)==stop-start
    return found

def run(lohi):
    lo,hi=lohi
    raw=sp.check_output([exe,str(lo),str(hi)],text=True)
    return verify(raw,lo,hi)

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable assertions")
    roots=coverage()
    assert roots==51
    for wrong in ["", "layer 1 boxes 51 total 51 bad 1\n", "layer 2 boxes 51 total 51 bad 0\n", "layer 1 boxes 49 total 49 bad 0\n"]:
        try:verify(wrong,1,2)
        except AssertionError:continue
        raise AssertionError("bad transcript passed")
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/"kite")
        sp.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off",
                "-fno-fast-math","kite.cpp","-o",exe],check=True)
        slices=[(i,min(37,i+3)) for i in range(1,37,3)]
        with ThreadPoolExecutor(4) as pool:
            counts=list(chain.from_iterable(pool.map(run,slices)))
    print("Exact parameter coverage and 4 transcript rejection tests passed.")
    print("36 layers, 51 root boxes per layer, d from 1/2048 through 9/128.")
    print("Trial counts by layer:",*counts)
    print("Trials:",sum(counts),"certified leaves:",(sum(counts)+36*roots)//2,"failures: 0")
    print("E within the residual chart, 7/8 <= e <= 2047/2049: instability certified.")
