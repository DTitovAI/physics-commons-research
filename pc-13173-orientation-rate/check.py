"""Exhaustive finite checks and numerical tests of the rate. Python >=3.9, standard library. Run without -O."""
from collections import Counter
from fractions import Fraction as R
from itertools import combinations_with_replacement, product
from math import factorial, prod, log, sqrt, asinh, atanh

def ensembles(n):
    def extend(paths):
        t = len(paths)+1
        if t > n:
            yield paths
            return
        for steps in product((0,1), repeat=n-t):
            row = list(range(t+1))
            for bit in steps:
                row.append(row[-1]+bit)
            if not paths or all(x <= y for x,y in zip(paths[-1],row)):
                yield from extend(paths+[row])
    return extend([])

def verify_ideal(n, paths):
    N = 2*n
    def member(i,j,k):
        if j > n:
            return not member(N+1-k,N+1-j,N+1-i)
        t = N+1-k
        return i <= t or i <= paths[t-1][n+i-j]
    cells = set()
    for c in combinations_with_replacement(range(1,N+1),3):
        assert member(*c) != member(*(N+1-v for v in reversed(c)))
        if member(*c):
            cells.add(c)
    for c in cells:
        for u in range(3):
            if c[u]>1 and (u==0 or c[u]>c[u-1]):
                assert c[:u]+(c[u]-1,)+c[u+1:] in cells
    for t,s in product(range(1,n+1),repeat=2):
        visible = [x for x in range(1,s+1) if (x,x+n-s,N+1-t) in cells]
        assert visible == list(range(1,1+paths[t-1][s]))
    return frozenset(cells)

def count(n):
    return prod(R(factorial(3*i+1), factorial(n+i)) for i in range(n))

def deletion(n):
    data=Counter()
    targets=Counter()
    for p in ensembles(n):
        q=tuple(tuple(v-1 for v in row[1:]) for row in p[1:])
        assert all(a<=b for a,b in zip(p[0],p[1]))
        data[q]+=1
        f=p[0]
        for s in range(2,n+1):
            x=f[s]+1
            y=x+n-s
            if x>s or x<3:
                continue
            def occ(i,j):
                a,b=sorted([i,j])
                return a<=f[n+a-b]
            assert not occ(x,y) and occ(x-1,y-1)
            a,b=occ(x-1,y),occ(x,y-1)
            bit=f[s]-f[s-1]
            if s==n:
                assert a==b
                assert a==(bit==0)
            else:
                assert a==(bit==0) and b==(f[s+1]>f[s])
            if a==b:
                targets[int(a)]+=1
    expected={}
    for q in ensembles(n-1):
        wall=[0]+[v+1 for v in q[0]]
        c=Counter({1:1})
        for s in range(2,n+1):
            c=Counter({x:c[x]+c[x-1] for x in range(1,wall[s]+1)})
        expected[tuple(map(tuple,q))]=sum(c.values())
    assert data==expected and sum(data.values())==count(n)
    print("deletion",n,"residuals",len(expected),"insertions",sum(data.values()),
          "two forced patterns",targets[0],targets[1])
    if n>=4:
        assert min(targets.values())>0 and len(targets)==2

def F(s):
    return (3+s-sqrt(9+6*s-3*s*s))/2
def p(s):
    return .5-1.5*(1-s)/sqrt(9+6*s-3*s*s)
def h(u):
    return -u*log(u)-(1-u)*log(1-u)
def integral(a,b):
    if b<=a:
        return 0.
    k=10000
    return sum(h(p(a+(b-a)*(i+.5)/k)) for i in range(k))*(b-a)/k
def rate(s,x):
    def gap(u):
        return F(u)+(s-u)*p(u)-x
    def bisect(a,b):
        for _ in range(53):
            mid=(a+b)/2
            if gap(mid)*gap(a)>0:
                a=mid
            else:
                b=mid
        return (a+b)/2
    l=bisect(0,s)
    r=bisect(s,1) if gap(1)<0 else 1.
    cost=integral(l,r)-(s-l)*h(p(l))-(r-s)*h(p(r))
    assert abs(gap(l))<1e-12 and (r==1 or abs(gap(r))<1e-12)
    assert cost>0
    return cost

def calculus():
    assert abs(integral(0,1)-log(27/16))<1e-7
    assert abs(2*asinh(1/sqrt(3))-8*atanh((2-sqrt(3))**2)-log(27/16))<1e-14
    for s in (.35,.7,.9,1.):
        vals=[rate(s,x*F(s)) for x in (.1,.5,.9)]
        assert vals[0]>vals[1]>vals[2]
        delta=1e-5
        q=18/(9+6*s-3*s*s)**1.5
        coeff=(2 if s==1 else 4)*sqrt(2*q)/(3*p(s)*(1-p(s)))
        ratio=rate(s,F(s)-delta)/delta**1.5/coeff
        assert abs(ratio-1)<.003
        print("S",s,"costs",*(round(v,7) for v in vals),"edge ratio",round(ratio,7))

def main():
    for n in range(1,6):
        all_ideals = [verify_ideal(n,p) for p in ensembles(n)]
        assert len(all_ideals)==len(set(all_ideals))==count(n)
        print("side",2*n,"distinct symmetric self-complementary ideals",len(all_ideals))
    for n in range(2,7):
        deletion(n)
    for n in range(1,41):
        for x,y in combinations_with_replacement(range(n+1),2):
            s=n+x-y
            radius2=4*n*n-2*n*(x+y)+x*x-x*y+y*y
            assert radius2-3*n*n == x*x-(3*n+s)*x+s*s
    print("radius polynomial through n=40 verified")
    calculus()
    print("Asymptotic rates are proved analytically. Numerical checks only for calculus.")

if __name__=="__main__":
    main()
