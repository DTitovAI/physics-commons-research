"""Finite checks. Standard library only. These tests do not prove convergence."""
from itertools import combinations
from fractions import Fraction as F
from math import comb
assert __debug__
lo,hi=F(45029952,10**8),F(45029953,10**8)
assert (1-lo)**4 > lo**3 and (1-hi)**4 < hi**3
def check(n,k,cols):
    # DP over all row masks. Count all minimum matchings separately for each mask.
    cur={0:(0,1)}
    for s,rev in cols:
        nex={}
        for m,(d,count) in cur.items():
            for l in range(k+1):
                r=1<<((s+l)%n)
                if r&m:continue
                j=l if rev else k-l
                val=d+(4*j-2*k+1)**2
                a,b=nex.get(m|r,(10**12,0))
                if val<a:nex[m|r]=(val,count)
                if val==a:nex[m|r]=(a,count+b)
        cur=nex
    if not cur:return 0
    opt=min(x[0] for x in cur.values())
    assert all(c==1 for v,c in cur.values() if v==opt)
    return 1
cases=feasible=0
for n in range(5,9):
    for k in range(1,(n-1)//2):
        for t in range(1,n):
            for cols in combinations([(a,b) for a in range(n) for b in range(2)],t):
                cases+=1
                feasible+=check(n,k,cols)
print('Cyclic column sets:',cases,'feasible:',feasible)
print('The unique minimum on each globally minimizing row mask passed.')
def jacobian(v,t,grid,values):
    return [values.get(tuple((a+s*b)%n for a,b,n in zip(i,v,grid)),0)
            for i in t for s in (-1,1)]
def full(t,grid,values):
    from itertools import product
    q=1000003
    piv={}
    for v in product(*(range(n) for n in grid)):
        raw=jacobian(v,t,grid,values)
        vec=[(x+y)%q for x,y in zip(raw[::2],raw[1::2])]
        for j in range(len(t)):
            if not vec[j]:continue
            if j not in piv:
                inv=pow(vec[j],-1,q)
                assert inv*vec[j]%q==1
                piv[j]=[x*inv%q for x in vec]
                break
            vec=[(x-vec[j]*y)%q for x,y in zip(vec,piv[j])]
    return len(piv)==len(t)
total=0
for P in [3,5,7,11,13]:
    for t in range(1,(P+3)//2):
        assert all(comb(t+j-1,j)%P for j in range(t))
        for sites in combinations([(i,) for i in range(P)],t):
            assert any(full(sites,(P,),{x:(1+i+3*b)**3+17*i*i+2**i for i,x in enumerate(sites)}) for b in range(5))
            total+=1
print('Direct full-rank witnesses for prime cyclic supports:',total)
# Shifted reflection for the odd lift in Z/30. Also test a non-split example in Z/32.
g=(30,2)
t=[(0,0),(2,0),(4,0),(10,0),(22,0),(3,0),(17,0),(6,1),(15,1),(23,1)]
assert full(t,g,{(0,0):5,(2,0):3,(4,0):11})
print('Shifted reflection example: full rank.')
assert full(t,(32,2),{(0,0):5,(2,0):3,(4,0):11})
print('Non-split case: full rank.')
