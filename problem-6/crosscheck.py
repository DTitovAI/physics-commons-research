"""Independent counting by Burnside and a dense, non-Pauli calculation at the maximizers."""
from itertools import combinations
from math import factorial, sqrt, prod
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import numpy as np
R=Path(__file__).resolve().parent
def partitions(n,m):
    if n==0:yield ();return
    for h in range(min(n,m),0,-1):
        for tail in partitions(n-h,h):yield (h,)+tail
def allgraphs(n,root):
    if n==0:return int(not root)
    count=Fraction()
    for part in partitions(n-root,n-root):
        cycles=Counter(part)
        denom=prod(d**a*factorial(a) for d,a in cycles.items())
        perm=[]
        for k in part+(1,)*root:
            a=len(perm);perm.extend([a+(j+1)%k for j in range(k)])
        pairs=set(combinations(range(n),2));orbits=0
        while pairs:
            e=next(iter(pairs));orbits+=1
            while e in pairs:
                pairs.remove(e);e=tuple(sorted(perm[j] for j in e))
        count+=Fraction(1<<orbits,denom)
    assert count.denominator==1
    return int(count)
def connected(limit):
    tot=[allgraphs(n,0) for n in range(limit+1)]
    rt=[allgraphs(n,1) for n in range(limit+1)]
    un=[0]*(limit+1);ro=[0]*(limit+1)
    # Every graph is a multiset of connected components.
    series=[1]+[0]*limit
    from math import comb
    for n in range(1,limit+1):
        un[n]=tot[n]-series[n]
        ro[n]=rt[n]-sum(ro[k]*tot[n-k] for k in range(1,n))
        series=[sum(series[j-n*k]*comb(un[n]+k-1,k) for k in range(j//n+1)) for j in range(limit+1)]
    return un,ro
def read(name):
    return [dict(s.split('=',1) for s in l.split()) for l in (R/name).read_text().splitlines()]
def check_dense(r):
    n=int(r['n']);g,b,c=map(int,r['arg'].split(','))
    amp=np.ones(1<<(n+1));ids=np.arange(len(amp))
    for j in range(n,0,-1):
        for k in range(j):
            if g>>k&1:amp*=1-2*((ids>>k)&(ids>>j)&1)
        g>>=j
    # Basis order is x_n,...,x_1,output. Contract with product density
    # matrices directly, without a graph stabilizer sum or Walsh transform.
    t=1/sqrt(7)
    prodstate=np.array([[1.]])
    for j in range(n):
        x=(-1)**(b>>j&1)*t;y=x*(-1)**(c>>j&1)
        site=np.array([[1+t,x-1j*y],[x+1j*y,1-t]])/2
        prodstate=np.kron(site,prodstate)
    mat=amp.reshape(-1,2)
    out=mat.T@prodstate.T@mat  # Choi contraction Tr_in[(rho x I)|G><G|]
    vec=np.array([np.trace(out),out[0,1]+out[1,0],out[0,0]-out[1,1],1j*(out[0,1]-out[1,0])])
    coeff=np.array([float(a)+sqrt(7)*float(d) for a,d in (s.split(':') for s in r['tuple'].split(',') if s)])
    err=max(abs(vec/vec[0]-coeff/coeff[0]))
    assert err<1.e-12,(r,vec,coeff)
    return float(err)
def main():
    assert __debug__
    a=read('search.txt');b=read('allroots.txt')
    assert len(a)==8 and len(b)==9
    un,ro=connected(10)
    assert un[2:]==[int(l.split()[-1]) for l in (R/'allroots.log').read_text().splitlines()]
    assert ro[2:10]==[int(v['rooted_iso']) for v in a]
    for u,v in zip(a,b):
        for k in ['max_facet','max_l1']:assert abs(float(u[k])-float(v[k]))<1.e-10
    for data in [a,b]:
        assert all(int(v['outside_poly'])==int(v['improve'])==0 for v in data)
    for n,v in enumerate(b,1):
        assert int(v['contractions'])==int(v['unrooted_LC'])*(n+1)*4**(n-1)
    print(json.dumps(dict(connected_unrooted=un[2:],connected_rooted=ro[2:10],
      through_8_rooted=sum(int(v['contractions']) for v in a),
      through_9_allroots=sum(int(v['contractions']) for v in b),
      equal_size=[int(v['n']) for v in b if int(v['equal_poly'])],
      dense_maximizers=len(a)+len(b),max_dense_error=max(check_dense(r) for r in a+b)),indent=2))
if __name__=='__main__':main()
