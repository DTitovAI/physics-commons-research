"""Exact controls for the cyclic-stabilizer obstruction. Python 3, NumPy, SymPy."""
from itertools import combinations, product
from pathlib import Path
import json
import sys
import numpy as np
import sympy as S

def shift(x,k,n):
    k %= n
    return ((x << k) | (x >> (n-k))) & ((1<<n)-1)

def times(a,b,n):
    y = 0
    while a:
        s = a & -a
        y ^= shift(b,s.bit_length()-1,n)
        a ^= s
    return y

def divide(f,g):
    while f and f.bit_length() >= g.bit_length():
        f ^= g << (f.bit_length()-g.bit_length())
    return f

def gcd(f,g):
    while g:
        f,g = g,divide(f,g)
    return f

def obstruction(n):
    assert n>=8
    r,s = (1,3) if n%7 else ((1,4) if n%15 else (n//15,3*(n//15)))
    a = 1 | (1<<r) | (1<<s)
    b = 1 | (1<<(n-r)) | (1<<(n-s))
    x,y = times(a,a,n), times(a,b,n)
    assert x.bit_count()==3 and y.bit_count()==7
    assert gcd(x,1+(1<<n))==gcd(y,1+(1<<n))==1
    return x,y

def fidelity(n,x,y):
    # Unique multiplier U = y/x. Average T amplitudes on each U-cycle.
    u = next(j for j in range(1<<n) if times(j,x,n)==y)
    image=[times(u,j,n) for j in range(1<<n)]
    assert sorted(image)==list(range(1<<n))
    assert all((i.bit_count()-j.bit_count())%4==0 for i,j in enumerate(image))
    seen=set()
    score=S.Integer(0)
    for j in range(1<<n):
        if j in seen:
            continue
        orbit=set()
        i=j
        while i not in orbit:
            orbit.add(i)
            i=image[i]
        assert i==j
        seen.update(orbit)
        total=sum(1 if (k.bit_count()-j.bit_count())%8==0 else -1 for k in orbit)
        score+=S.Rational(total**2,len(orbit))
    assert score/(1<<n)<=S.Rational(7,8)
    return score/(1<<n)

def seven_rays():
    n=7
    def phase(x,d,m):
        return (d*x.bit_count()+2*sum((x&shift(x,j+1,n)).bit_count()
                                      for j in range(3) if m>>j&1))%4
    def bits(x):
        return format(x,'07b')[::-1]
    lookup={}
    for g in range(1,1<<(n+1),2):
        if divide((1<<n)+1,g):
            continue
        basis=[g<<i for i in range(n+1-g.bit_length())]
        span=[0]
        for b in basis:
            span += [x^b for x in span]
        for h in ([0] if 127 in span else [0,127]):
            for d,m in product(range(4),range(8)):
                def f(x):
                    return (phase(x^h,d,m)-phase(h,d,m))%4
                entries=[-1]*128
                for x in span:
                    entries[x^h]=f(x)
                key=tuple(entries)
                if key in lookup:
                    continue
                D=[f(x) for x in basis]
                Q=[[i,j] for i,j in combinations(range(len(D)),2)
                   if (f(basis[i]^basis[j])-D[i]-D[j])%4]
                lookup[key]=dict(shift=bits(h),basis=list(map(bits,basis)),d=D,Q=Q)
    assert len(lookup)==66
    return np.array(list(lookup)).T,list(lookup.values())

# The even columns have real entries. The parameter t has coefficient 1/8,
# -1 or 1, respectively. Positions are in the deterministic order of seven_rays.
I=S.I
roots=[6-2*I,2-2*I,2-2*I,2+2*I,2-2*I,2+2*I,2+2*I,6+2*I,2,2,0]
roots=list(map(S.sympify,roots))
slopes=[S.Rational(1,8)]*8+[-1,-1,1]

def classify():
    Q,states=seven_rays()
    ix=np.array([i for i in range(128) if i.bit_count()%2==0])
    iy=127-ix
    cols=np.flatnonzero(np.all(Q[iy,:]==-1,axis=0))
    assert len(cols)==11
    A=Q[np.ix_(ix,cols)]
    assert set(A.flat)=={-1,0,2}
    E=S.Matrix(np.where(A==-1,0,1-A).tolist())
    assert E.rank()==10
    assert E*S.Matrix(slopes)==S.zeros(64,1)
    assert E*S.Matrix([-c*r for c,r in zip(slopes,roots)])==S.Matrix([I**(int(i).bit_count()//2) for i in ix])
    def which(v):
        if (v<0).all():
            return -1,-1
        for j,col in enumerate(A.T):
            if np.all((col<0)==(v<0)):
                phases=set((v[v>=0]-col[v>=0])%4)
                if len(phases)==1:
                    return j,int(phases.pop())
        raise AssertionError('unrecognized parity ray')
    paired={}
    for col,st in zip(Q.T,states):
        i,h=which(col[ix])
        j,k=which(col[iy])
        assert i==j or min(i,j)==-1
        code=4 if i<0 else 5 if j<0 else (k-h)%4
        paired[max(i,j),code]=st
    assert set(paired)==set(product(range(11),range(6)))
    return paired

# Store Q(i) + eta Q(i) in two exact Gaussian coordinates, eta=exp(-i*pi/4).
# All computations below are linear over Q(i), so eta never gets rounded.
def add(a,b):
    return tuple(S.expand(x+y) for x,y in zip(a,b))
def sub(a,b):
    return tuple(S.expand(x-y) for x,y in zip(a,b))
def scale(q,a):
    return tuple(S.expand(q*x) for x in a)
def root(r):
    return (r,0),(0,S.conjugate(r))
def options(t,u):
    out=[]
    for r in roots:
        a,b=root(r)
        ev,od=sub(t,a),sub(u,b)
        if ev==(0,0):
            out.append([] if od==(0,0) else [4])
        elif od==(0,0):
            out.append([5])
        else:
            out.append(next(([j] for j in range(4) if scale(I**j,ev)==od),[4,5]))
    return out

def optimum():
    # Lines A*t+B*u=C. Include both coordinate axes at every root.
    lines=[]
    for r in dict.fromkeys(roots):
        a,b=root(r)
        lines += [(1,0,a),(0,1,b)]
        lines += [(-I**j,1,sub(b,scale(I**j,a))) for j in range(4)]
    points={}
    for (a,b,c),(d,e,f) in combinations(lines,2):
        delta=S.sympify(a*e-b*d)
        if not delta:
            continue
        t=scale(1/delta,sub(scale(e,c),scale(b,f)))
        u=scale(1/delta,sub(scale(a,f),scale(d,c)))
        if (t,u) not in points:
            p=options(t,u)
            points[t,u]=(sum(map(len,p)),p)
    best=min(points.values(),key=lambda item:item[0])
    print('t=7: 66 rays, 11 parity pairs, even rank 10')
    print('Distinct intersections:',len(points),'minimum number of cyclic rays:',best[0])
    return best

if __name__=='__main__':
    for n in range(8,1001):
        a,b=obstruction(n)
        if n<=12:
            print('t=%d: masks %s and %s, fidelity upper bound %s'%(n,hex(a),hex(b),fidelity(n,a,b)))
    print('Unit and weight tests passed for t=8,...,1000.')
    paired=classify()
    r,spec=optimum()
    obj={'decompositions':[{'t':7,'states':[paired[j,k] for j,ks in enumerate(spec) for k in ks]}]}
    path=Path(__file__).parent/'submission'/'decompositions.json'
    if sys.argv[1:]==['--write']:
        path.write_text(json.dumps(obj,indent=2)+'\n')
    assert json.loads(path.read_text())==obj
    print('Seven-qubit minimizing support matches the submitted control.')
