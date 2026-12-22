"""Exact, independent certificate verifier. No solver, data downloads or floating point."""
from itertools import product,combinations_with_replacement
from math import gcd
from pathlib import Path
import json,sys
def require(test,msg):
    if not test: raise ValueError(msg)
def idx(x,y):return (x%3)*3+y%3
def group():
    # Form the images of (0,0), (1,0), (0,1) from a positively oriented frame.
    out=set()
    for a,b,c,d in product(range(3),repeat=4):
        if (a*d-b*c)%3!=1:continue
        for s,t in product(range(3),repeat=2):
            out.add(tuple(idx(s+a*x+c*y,t+b*x+d*y) for x,y in product(range(3),repeat=2)))
    require(len(out)==216,'affine group')
    return out
def orbit(x,perms):
    return {tuple(x[i] for i in p) for p in perms}
def fuse(x,y):
    z=[]
    for k in (0,3,6):
        a,b,c=x[k:k+3]
        d,e,f=y[k:k+3]
        z.extend((a*d+b*f+c*e,a*e+b*d+c*f,a*f+b*e+c*d))
    g=gcd(*z)
    return tuple(v//g for v in z) if g else (0,)*9
def ints(t):return len(t)==9 and all(type(x)==int for x in t)
def run(cert):
    perms=group()
    seeds=cert['orbits']
    require(all(ints(v) for v in seeds),'integral orbit seeds')
    rays=sorted(set().union(*(orbit(v,perms) for v in seeds)))
    require((-13,11,11,11,11,11,11,11,11) in rays,'noise 9/25')
    require((1,1,1,0,0,0,0,0,0) in rays,'free preparations')
    require(all(sum(v)>0 and min(v)*75>=-13*sum(v) for v in rays),'fidelity bound')
    valid=set()
    for z,d,terms in cert['products']:
        require(ints(z) and type(d)==int and d>0,'numerator or denominator')
        y=[0]*9
        for j,a in terms:
            require(type(j)==type(a)==int and 0<=j<len(rays) and a>0,'nonnegative coefficients')
            for k,w in enumerate(rays[j]):y[k]+=a*w
        require(y==[d*t for t in z],'conic identity')
        valid.update(orbit(z,perms))
    count=zero=0
    for v,w in combinations_with_replacement(rays,2):
        f=fuse(v,w)
        count+=1
        if not any(f):zero+=1
        else:require(f in valid,'uncovered product')
    print('seeds',len(seeds),'rays',len(rays),'identities',len(cert['products']),'pairs',count,'zero products',zero)
    print('PASS: minimum normalized coordinate >= -13/75. Hence Strange fidelity <= 19/25.')
if __name__=='__main__':
    run(json.loads(Path(__file__).with_name('cone.json').read_text()))
