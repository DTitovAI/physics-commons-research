"""Exact determinants in finite fixed-point algebras for a rational family."""
from fractions import Fraction as Q


def trim(p):
    while len(p)>1 and not p[-1]:
        p.pop()
    return p


def add(p,q,c=1):
    v = p[:] + [Q(0)]*max(0,len(q)-len(p))
    for i,x in enumerate(q):
        v[i] += c*x
    return trim(v)


def mul(p,q):
    v = [Q(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            v[i+j] += x*y
    return trim(v)


def derivative(p):
    return [i*x for i,x in enumerate(p) if i] or [Q(0)]


def norm(p,F):
    n = len(F)-1
    columns = []
    for _ in range(n):
        while len(p)>n:
            p = add(p,[Q(0)]*(len(p)-n-1)+F,-p[-1]/F[-1])
        columns.append(p+[Q(0)]*(n-len(p)))
        p = trim([Q(0)]+p)
    res = Q(1)
    for i in range(n):
        j = next((k for k in range(i,n) if columns[k][i]),None)
        if j is None:
            return Q(0)
        if j != i:
            columns[i],columns[j]=columns[j],columns[i]
            res = -res
        res *= columns[i][i]
        for k in range(i+1,n):
            t = columns[k][i]/columns[i][i]
            columns[k] = [x-t*y for x,y in zip(columns[k],columns[i])]
    return res


def run(a,b,c):
    # (a z^2+c)/(z^2+b) with critical points 0 and infinity.
    assert a*b != c
    P,R = [Q(0),Q(1)],[Q(1)]
    vals = []
    for n in range(1,4):
        u,v = mul(P,P),mul(R,R)
        P,R = add([a*x for x in u],v,c),add(u,v,b)
        F = add(P,[Q(0)]+R,-1)
        assert len(F)==2**n+2  # infinity is not fixed for these cases
        top = add(mul(derivative(P),R),mul(P,derivative(R)),-1)
        den = norm(R,F)
        assert den
        D = norm(top,F)/den**2
        assert (D==0)==(P[0]==0)
        if n==1:
            assert D==8*c/(a*b-c)
        vals.append(D)
    return vals


cases = [(1,1,0),(1,1,-1),(Q(2,5),Q(-8,5),Q(-8,5)),(1,Q(5,16),Q(1,32)),(3,2,1)]
for pars,expected in zip(cases,[[1,2,3],[2],[3],[],[]]):
    D = run(*map(Q,pars))
    zeros = [i for i,d in enumerate(D,1) if d==0]
    assert zeros==expected
    print("a,b,c =",*pars,"D1 =",D[0],"zero periods through 3 =",zeros)
# The penultimate case has a double fixed point 1/4 with multiplier 1.
assert run(*map(Q,cases[-2]))[0]==Q(8,9)
print("Fixed-divisor norms and critical periods agree, including the double root.")
