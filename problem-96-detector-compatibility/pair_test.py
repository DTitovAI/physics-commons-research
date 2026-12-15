"""Exact joint derivative test, independent of the parity and divisibility formula."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
helpers=run_path(str(Path(__file__).with_name("check.py")))
subsets,derivative_rank,reduce_columns=(helpers[k] for k in ('subsets','derivative_rank','reduce_columns'))
from math import prod, factorial
from collections import Counter

def row(k,d,v):
    order=sorted(range(8),key=lambda i:d[i]==0)
    return {sum(1<<j for j,i in enumerate(order) if m>>i&1):
            F(a*prod(d[i] or 1 for i in range(8) if m>>i&1)) for m,a in v.items()}
def matrix(k,t):
    # Build D on all monomials of degree t. Keep a preimage with each basis pivot.
    result={}
    for mask in subsets(8,t):
        vec=Counter({mask^(1<<i):F(1) for i in range(k) if mask>>i&1})
        pivot=Counter({mask:F(1)})
        reduce_both(result,vec,pivot)
        if not vec:continue
        z=vec[min(vec)]
        for a in (vec,pivot):
            for x in a:a[x]/=z
        result[min(vec)]=(vec,pivot)
    return result
def reduce_both(result,v,lift):
    while v and min(v) in result:
        m=min(v)
        z=v[m]
        for a,b in zip((v,lift),result[m]):
            for i,x in b.items():
                a[i]=a.get(i,0)-z*x
                if not a[i]:del a[i]

target={sum(1<<(2*j+i) for j,i in enumerate(bits)):F(1)
        for bits in product(range(2),repeat=4) if sum(bits)%2==0}
def candidates(k):
    for d in product((0,1,-1),repeat=8):
        if sum(bool(x) for x in d)==k and not reduce_columns(row(k,d,target),derivative_rank(k)):
            yield d
dense=list(candidates(8))
sparse=list(candidates(4))
assert (len(dense),len(sparse))==(128,48)
A=matrix(8,5)
assert len(A)==56
B=matrix(4,6)
count=0
for d in dense:
    v=row(8,d,target)
    q={}
    reduce_both(A,v,q)
    assert not v
    # With signs, substitution equals its own inverse. Undo the dense row scaling.
    q=row(8,d,{i:-x for i,x in q.items()})
    w=Counter()
    for m,a in q.items():
        for i,t in enumerate(d):
            if (m>>i)&1:w[m^(1<<i)]+=a*t
    assert {i:x for i,x in w.items() if x}==target
    for e in sparse:
        r=row(4,e,q)
        reduce_both(B,r,{})
        assert r
        count+=1
print('dense derivative rank',len(A),'mixed pairs excluded by the two-slot test',count)
assert count==6144
def budget(q):return (1-q)**4+24*q**4
assert F(1,2**8)*F(9,32)*8**4/factorial(4)==F(24,128)
assert F(2,16)*F(1,2)**4==F(1,128)
assert budget(F(11,25))==F(15592,15625)
assert budget(F(441,1000))>1
print('numerator at 44 percent',budget(F(11,25)),'at 44.1 percent',budget(F(441,1000)))
