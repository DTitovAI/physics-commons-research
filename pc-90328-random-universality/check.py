"""Exact small-instance tests. No external libraries or network access."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction
from math import comb
from random import Random

def matrices(n, loops=True):
    sites=[(i,j) for i in range(n) for j in range(i+(not loops),n)]
    for v in product(range(2),repeat=len(sites)):
        a=[0]*n
        for (i,j),x in zip(sites,v):
            a[i]|=x<<j
            a[j]|=x<<i
        yield tuple(a)

def rank(rows):
    b={}
    for x in rows:
        while x:
            i=x.bit_length()
            if i not in b:
                b[i]=x
                break
            x^=b[i]
    return len(b)

def inv(a,w):
    n=len(w)
    inds=[i for i,s in enumerate(w) if s!=2]
    mask=sum(1<<i for i in inds)
    m=[((a[i]&mask)^(w[i]<<i))|(1<<(i+n)) if i in inds else 0 for i in range(n)]
    for i in inds:
        j=next((j for j in inds if j>=i and (m[j]>>i)&1),None)
        if j is None:
            return None
        m[i],m[j]=m[j],m[i]
        for j in inds:
            if i!=j and (m[j]>>i)&1:
                m[j]^=m[i]
    return tuple(x>>n for x in m)

def distance():
    pairs=repairs=0
    # All loop choices are absorbed by permuting the two active letters.
    for a in matrices(4,False):
        items={w:inv(a,w) for w in product(range(3),repeat=4)}
        ok={w:p for w,p in items.items() if p is not None}
        for w,p in items.items():
            if p is None:
                d=[i for i,c in enumerate(w) if c!=2]
                m=sum(1<<i for i in d)
                r=rank([(a[i]&m)^(w[i]<<i) for i in d])
                assert any(tuple(s if i in h else 2 for i,s in enumerate(w)) in ok
                           for h in combinations(d,r))
                repairs+=1
        for (w,p),(v,q) in combinations(ok.items(),2):
            assert rank([i^j for i,j in zip(p,q)])==sum(i!=j for i,j in zip(w,v))
            pairs+=1
    print('4-site distinct usable pairs checked',pairs,'singular repairs checked',repairs)

def matvec(a,x):
    return sum((bin(r&x).count('1')%2)<<i for i,r in enumerate(a))

def schur(a,t,w):
    p=inv([x>>t for x in a[t:]],w)
    if p is None:
        return None
    out=[]
    for i in range(t):
        u=matvec(p,a[i]>>t)
        row=a[i]
        for j in range(t):
            row^=(bin(u&(a[j]>>t)).count('1')%2)<<j
        out.append(row&((1<<t)-1))
    return tuple(out)

def simple(a):
    return tuple(x&~(1<<i) for i,x in enumerate(a))

def lc(a,i):
    return simple([x^(a[i] if (x>>i)&1 else 0) for x in a])

def checkvm():
    t=3
    count=two=0
    for a in matrices(5,False):
        # LC orbit followed by restriction to the first three vertices.
        seen={a}
        stack=[a]
        while stack:
            g=stack.pop()
            for i in range(len(g)):
                h=lc(g,i)
                if h not in seen:
                    seen.add(h)
                    stack.append(h)
        graphs={tuple(x&7 for x in g[:t]) for g in seen}
        for w in product(range(3),repeat=2):
            h=schur(a,t,w)
            if h is not None:
                assert simple(h) in graphs
                count+=1
                if w==(0,0):
                    two+=1
    print('5-site attainable outputs checked',count,'including double-zero edge pivots',two)

def twoblocks():
    rng=Random(3328)
    count=0
    for _ in range(2000):
        t,m,u=3,5,4
        n=t+m+u
        a=[0]*n
        for i in range(n):
            for j in range(i,n):
                if rng.randrange(2):
                    a[i]|=1<<j
                    a[j]|=1<<i
        w=tuple(rng.randrange(3) for _ in range(m))
        d=tuple(rng.randrange(2) for _ in range(u))
        inds=list(range(t))+list(range(t+m,n))+list(range(t,t+m))
        b=[sum(((a[i]>>j)&1)<<k for k,j in enumerate(inds)) for i in inds]
        g=schur(b,t+u,w)
        if g is not None:
            assert schur(g,t,d)==schur(a,t,w+d)
            count+=1
    print('single versus two-stage eliminations',count)

def symmetric():
    h=[Fraction(1),Fraction(1,2)]
    for n in range(2,6):
        h.append(h[-1]/2+(1-Fraction(1,2**(n-1)))*h[-2]/2)
        assert sum(rank(a)==n for a in matrices(n))==h[n]*2**(n*(n+1)//2)
    corners=Counter()
    for a in matrices(5):
        if rank(a)==5:
            corners[a[0]&3,a[1]&3]+=1
    assert len(corners)==8 and min(corners.values())>=2**(15-3)/8
    print('invertibility probabilities',*[str(x) for x in h])
    print('5 by 5 invertible completions of each 2 by 2 corner',sorted(corners.values()))

def gram():
    # Three cosets in dimension 7, one fixed leading coordinate.
    vals=[]
    for swap in [False,True]:
        def dual(x):
            if not swap:
                return x
            return (x&64)|((x&21)<<1)|((x&42)>>1)
        cnt=Counter()
        for x,y in product(range(64),range(64,128)):
            a=dual(x)
            b=dual(y)
            first=bin(a&y).count('1')%2
            for z in range(64,128):
                cnt[first,bin(a&z).count('1')%2,bin(b&z).count('1')%2]+=1
        assert len(cnt)==8
        assert max(cnt.values())*8 <= 64**3*(1+2**(9-6))**3
        vals.append((min(cnt.values()),max(cnt.values())))
    # Check a nontrivial relative bound via the exact 2-column formula.
    for h in range(12,65):
        assert 1+Fraction(1,2**h) <= (1+Fraction(64,2**h))**2
    print('affine Gram frequencies (min,max), ordinary and alternating restrictions',vals)

def finite():
    # A conservative large-t consistency check using only integer exponents.
    # lambda in (3/2, 8/5), t is a square. m need not be evaluated in floats.
    t=10**6
    r=1000
    b=comb(t,2)
    m0=b*5//8
    m1=2*b//3+t*r+1
    l=(1+6*m1//(20*t)).bit_length()
    # sum_{j<20t} binom(m,j) 2^j <= (6m/(20t))^(20t)
    logloss=20*t*l
    assert 3*t*r//2-logloss-4>t*r+6
    assert 5*m1//4-b-3*t*r//2+logloss< -2*t*r
    assert 2+8*m1//5-3*t*(3*t+1)//2 < -t*t
    assert t-m0//4+(m1+11)//12 < -t*t//32
    assert 13*t-m0//4+(3*t).bit_length()+2 < -2*t*r
    assert 13*t-14*t+(3*t).bit_length()+2 < 0
    assert m0//12 > 2*t*r
    assert (m1+t+3*r*t).bit_length()*t+b-r*t*r < -t*t//4
    print('large-t exponent slack check passed for t =',t)

if __name__=='__main__':
    assert __debug__
    distance()
    checkvm()
    twoblocks()
    symmetric()
    gram()
    finite()
