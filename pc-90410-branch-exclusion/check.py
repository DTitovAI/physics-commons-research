"""Run without -O. All coverage is generated, with no external inputs."""
import sys,os
from fractions import Fraction as F
from math import comb
from concurrent.futures import ProcessPoolExecutor
from trap import certify
from boxes import check,roots,root

def radial():
    for l,t,n,neumann in [(1,4,5,True),(2,11,5,True),(3,20,7,True),(1,20,5,False)]:
        a=[F(1)]
        for j in range(1,n+1):
            a.append(-a[-1]*F(t,2*j*(2*l+2*j+1)))
        assert a[-1]<0
        assert all(sum(a[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))>0 for i in range(n+1))
        if neumann:assert sum((l+2*j)*v for j,v in enumerate(a))>0
    print('radial bounds passed',flush=True)

def run(job):
    check(*job)
    return True

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    radial()
    for m in (0,1,2):certify(m)
    for row in roots:root(*row)
    jobs=[(m,False,i,p) for m,p in enumerate([6,3,1]) for i in range(p)]
    jobs+=[(m,True,0,1) for m in (0,1,2)]
    with ProcessPoolExecutor(max_workers=min(4,os.cpu_count() or 1)) as pool:
        assert all(pool.map(run,jobs))
    print('PASS. All real and upper half-plane sector boxes exhausted.',flush=True)
