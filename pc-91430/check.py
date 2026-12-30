"""Exact PC-91430 certificate. Standard Python 3, with assertions enabled."""
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache

MAX = 32
counts = Counter()
def patterns(l):
    # The floor changes and all circular comparisons among l+2 sites
    # are fixed in each Farey interval of order l+1.
    f = sorted({Q(i,b) for b in range(1,l+2) for i in range(b+1)})
    seen=set()
    for a,b in zip(f,f[1:]):
        p,d=a.numerator+b.numerator,a.denominator+b.denominator
        for j in range(l):
            y=[((j-i)*p)%d for i in range(-1,l+1)]
            hi=max(y[1:-1])
            if min(y[0],y[-1])<=hi:continue
            w=tuple(int(x<z) for x,z in zip(y[1:-2],y[2:-1]))
            assert len(w)==l-1
            seen.add((w,j))
    return sorted(seen)

def add(x,y,p=1,q=1):
    return tuple(p*a+q*b for a,b in zip(x,y))
def mul(x,p):
    return tuple(p*a for a in x)
def det2(x,y,i,j):
    return x[i]*y[j]-x[j]*y[i]
def det3(x,y,z):
    return x[0]*det2(y,z,1,2)-x[1]*det2(y,z,0,2)+x[2]*det2(y,z,0,1)
def det4(x,y,z,t):
    return (det2(x,y,0,1)*det2(z,t,2,3)-det2(x,y,0,2)*det2(z,t,1,3)
           +det2(x,y,0,3)*det2(z,t,1,2)+det2(x,y,1,2)*det2(z,t,0,3)
           -det2(x,y,1,3)*det2(z,t,0,2)+det2(x,y,2,3)*det2(z,t,0,1))

def step(k,w,j):
    # Entries of four-column rows multiply (first low, first high, L, point load).
    a,b,L,F=[tuple(int(i==s) for i in range(4)) for s in range(4)]
    c,d=(0,0,0,0),L
    f=add(mul(L,2),add(a,b,1,-2))
    # After the i-th internal wrap all moving rows are scaled by 3**i.
    lens=[k]+[k+x for x in w]+[k]
    l=len(w)+1
    for i,h in enumerate(lens):
        # Transport through a stretch. The term at its first site is
        # H^{-1}(1,0) times the load if that site is the marked landing.
        if i==j+1:
            probe=a
            c=add(c,F,1,2*3**(i-1))
            d=add(d,F,1,3**(i-1))
        u,v=add(a,c,h,1-h),add(b,d,h,1-h)
        x,y=add(a,c,h+1,-h),add(b,d,h+1,-h)
        if i==l:break
        if i==l-1-j:
            opposite=v
        a,b,c,d=mul(y,-9),add(x,y,3,-6),mul(v,-1),add(u,v,3,-2)
    R,Z=x,y
    g=add(mul(R,2),add(u,v,-2,1))
    return L,R,Z,f,g,probe,opposite

def tests(k,w,j):
    L,R,Z,f,g,p,o=step(k,w,j)
    yield det3(R,Z,f)
    for s in [0,2]:
        yield det3(p,Z,add(f,L,k,s))
    for s in [0,2]:
        yield det3(p,Z,add(g,R,k,s))
    if w==w[::-1]:
        # Bernstein numerators of the common-tail quadratic on [0,2/k]
        a,b=mul(f,k),add(f,L,k,2)
        c,d=mul(g,k),add(g,R,k,2)
        yield det4(a,Z,c,o)
        yield det4(a,Z,d,o)+det4(b,Z,c,o)
        yield det4(b,Z,d,o)

def same(v):
    return min(v)>0 or max(v)<0
def stable(seq):
    # Newton expansion about the first sample, in binom(k-start,i).
    out=[]
    while seq:
        out.append(seq[0])
        seq=[y-x for x,y in zip(seq,seq[1:])]
    return bool(out[0]) and all(t*out[0]>=0 for t in out)

@lru_cache(None)
def tail_maps(k):
    # scaled stiffness x=k*s; each map stored as a monotone Schur update.
    out=set()
    for h in [k-1,k]:
        out.add((Q(2*k,h+1),Q(k*k,(h+1)**2),Q(2*k,h+1)))
    for w in sorted({w for w,j in allwords}):
        L,R,Z,f,g,_,_=step(k,w,0)
        den=det3(L,Z,R)
        a=Q(k*det3(f,Z,R),den)
        b=Q(3**(len(w)+1)*k*det3(L,Z,f),den)
        c=Q(k*det3(L,Z,g),den)
        assert b==Q(k*det3(g,Z,R),den*3**(len(w)+1)) and a*c>b*b>0 and 0<a<=2 and 0<c<=2
        out.add((a,b*b,c))
    return sorted(out)
def search(k,t,depth,outer):
    for a,h,c in tail_maps(k):
        def comp(x):return outer(a-h/(c+x))
        lo,hi=comp(Q(0)),comp(Q(2))
        def val(x):
            if len(t)==2:return (2-x)*t[0]+x*t[1]
            return (2-x)**2*t[0]+(2-x)*x*t[1]+x*x*t[2]
        vals=[val(lo),val(hi)]
        if len(t)==3:vals.append(4*val((lo+hi)/2)-sum(vals))
        if not same(vals) and (depth>=4 or not search(k,t,depth+1,comp)):return False
    counts['max depth']=max(counts['max depth'],depth)
    return True

def check(w,j):
    l=len(w)+1
    degree=4*(l+1)+2
    table=[]
    for k in range(1,200+degree+1):
        v=list(tests(k,w,j))
        table.append(v)
        if len(table)<degree+1:continue
        n=k-degree
        if all(stable(list(z)) for z in zip(*table[-degree-1:])):
            counts['max start']=max(counts['max start'],n)
            last=n
            break
    else:raise AssertionError(('increase sample bound',w,j))
    for r,v in enumerate(table[:last],1):
        assert v[0], ('link',w,j,r)
        for i,s in [(1,v[1:3]),(3,v[3:5]),(5,v[5:])]:
            if s and not same(s):
                assert r<last, ('different eventual signs',w,j,r,i)
                counts['refinements']+=1
                assert search(r,s,1,lambda x:x),('tail',w,j,r,i)
    counts['words']+=1
    counts['individual k tests']+=last-1

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    allwords=[t for l in range(1,MAX+1) for t in patterns(l)]
    for w,j in allwords:check(w,j)
    print('maximum internal wraps =',MAX)
    for k in sorted(counts):print(k,'=',counts[k])
    print('PASS: all links, both one-tail directions, and all palindromic common-tail tests')
