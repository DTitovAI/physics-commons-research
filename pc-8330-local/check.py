"""PC-8330. End-to-end integer example. Standard Python 3.9+, no input.
Run without -O. Model generation and data-only tests are separate.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as comb_rep
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions on")

def unit(i, n):
    return tuple(int(i == j) for j in range(n))

def add(v, w, sign=1):
    return tuple(a+sign*b for a,b in zip(v,w))

def canon(u):
    return max(u, tuple(-v for v in u))

def quotient(rows, m):
    # Rational row echelon form. Track the residue of each formal edge.
    piv = {}
    for row in rows:
        v = list(map(F,row))
        for i in range(m):
            if not v[i]:
                continue
            if i not in piv:
                piv[i] = [x/v[i] for x in v]
                break
            v = [x-v[i]*y for x,y in zip(v,piv[i])]
    free = [j for j in range(m) if j not in piv]
    vectors = {j:unit(i,len(free)) for i,j in enumerate(free)}
    for i in sorted(piv,reverse=True):
        v = (0,)*len(free)
        for j in range(i+1,m):
            if piv[i][j]:
                v = add(v,vectors[j],-piv[i][j])
        vectors[i] = tuple(int(x) if int(x)==x else x for x in v)
    return [vectors[j] for j in range(m)], len(piv)

def labels(d, g, rad):
    # g contains sorted interval midpoints. No level labels or matrix elements.
    m = len(g)
    assert g[0]>rad and all(b-a>2*rad for a,b in zip(g,g[1:]))
    u = [unit(i,m) for i in range(m)]
    rows = [add(add(u[i],u[j]),u[k],-1)
            for i,j,k in combinations(range(m),3) if abs(g[i]+g[j]-g[k])<=3*rad]
    v,rank = quotient(rows,m)
    assert rank == m-d+1
    known = set(map(canon,v))
    assert len(known) == m
    reps = defaultdict(list)
    for i,j in combinations(range(m),2):
        for s in (1,-1):
            key = canon(add(v[i],v[j],s))
            if key not in known:
                reps[key].append(abs(g[i]+s*g[j]))
    return rank, list(reps.values())

def complete(d, g, rad=0):
    q = d*(d-1)//2-len(g)
    assert 0<=q<=d-4
    rank, reps = labels(d,g,rad)
    hits = [a for a in reps if len(a)>=3]
    assert len(hits)==q
    assert all(max(a)-min(a)<=4*rad for a in hits)
    return rank, sorted((a[0],len(a)) for a in hits)

# Exact synthetic meter. Unit = 1/B. Arguments j*u/H with u <= 72, j <= 55.
B,A,H,D = 10**200,10**60,4000,6
levels = (0,1,4,13,32,71)
first = (4,1,1,0,1,2)
second = (0,1,1,3,4,0)
third = (0,0,1,7,1,0)
assert all(sum(v)==9 for v in (first,second,third))
assert all(sum(s*isqrt(a*b) for a,b,s in zip(first,v,[1,1,1,1,-1,1]))==0
           and all(isqrt(a*b)**2==a*b for a,b in zip(first,v)) for v in (second,third))
assert H>55*72 and factorial(150)>B
denom = [H**(2*l)*factorial(2*l) for l in range(75)]

@lru_cache(None)
def cosine(n):
    assert 0<=n<H
    z = sum((-1)**l*(B*n**(2*l)//den) for l,den in enumerate(denom))
    # One floor per term and one remainder, then project to [-1,1].
    return min(B,max(-B,z))

def mass(E,v):
    pairs = Counter()
    for i,a in enumerate(E):
        for j,b in enumerate(E):
            pairs[abs(a-b)] += v[i]*v[j]
    return +pairs

def meter(v):
    weights = mass(levels,v)
    out = []
    for j in range(1,56):
        x = sum(z*cosine(j*g) for g,z in weights.items())//81
        assert 3*B//4 < x <= B
        out.append(F(2*x*(B-x),D*B**2))
    return out

# Data side. Branch follows from the declared time and bandwidth.
def upper(c):
    r = (1-2*D*c)*B*B
    y = isqrt(r.numerator)
    assert r.denominator==1 and y*y==r and (B+y)%2==0
    return (B+y)//2

def moments(dataset):
    seq = [None]+[sum(map(upper,v)) for v in zip(*dataset)]
    def even(j):
        return seq[28+j]+seq[28-j]
    return [2*even(j)-even(j+1)-even(j-1) for j in range(27)]  # scale 4B

def linear(p,a):
    # Multiply a Chebyshev polynomial by 2(Ax-a).
    v = [0]*(len(p)+1)
    for j,c in enumerate(p):
        v[j+1] += A*c
        v[abs(j-1)] += A*c
        v[j] -= 2*a*c
    return v

def certify(M,trials):
    centers = [cosine(g)*A//B for g in trials]
    R = 10**44
    # For g >= 1 the derivative magnitude on the +/-1e-8 interval
    # is at least 1/(4H^2). The center error is below 2/A.
    assert all(1<=g<=71 for g in trials)
    assert F(R+2,A)<F(1,4*H**2*10**8)
    ratios = []
    for i,a in enumerate(centers):
        p = [1]
        for j,b in enumerate(centers):
            if i!=j:
                p = linear(linear(p,b),b)
        w = linear(linear(p,a),a)
        for j,v in enumerate(p):
            w[j] -= 4*R*R*v
        assert len(w)==len(M)
        tested = -sum(c*t for c,t in zip(w,M))
        allowance = 4*2400*sum(map(abs,w))
        assert tested>allowance
        ratios.append(tested//allowance)
    print("certificates",len(ratios),"min ratio floor has",len(str(min(ratios))),"digits")
    return complete(D,trials,F(1,10**8))

def propose(M):
    # Candidate generator only: solve L(T_i P)=0 for deg P=13 and
    # locate trial integer bins by sign changes at half-integers.
    # No decisions rely on this grid or on the quality of this fit.
    m = (len(M)-1)//2
    T = [[M[i+j]+M[abs(i-j)] for j in range(m+1)] for i in range(m)]
    prev = 1
    for k in range(m):
        p = T[k][k]
        assert p!=0
        for i in range(k+1,m):
            for j in range(k+1,m+1):
                u = T[i][j]*p - T[i][k]*T[k][j]
                assert u%prev==0
                T[i][j] = u//prev
        prev = p
    co = [0]*m+[prev]
    for i in range(m-1,-1,-1):
        y = -sum(T[i][j]*co[j] for j in range(i+1,m+1))
        assert y%T[i][i]==0
        co[i] = y//T[i][i]
    def sign(k):
        # Cosine of (2k+1)/(2H) by the half-angle identity.
        a = isqrt((B+cosine(2*k+1))*B//2)*A//B
        v = [1,a]
        for j in range(2,m+1):
            v.append(2*a*v[-1]-A*A*v[-2])
        return sum(co[i]*v[i]*A**(m-i) for i in range(m+1))>0
    t = [sign(k) for k in range(72)]
    return [k for k in range(1,72) if t[k-1]!=t[k]]


M = moments([meter(first),meter(second)])
trials = propose(M)
print("trial centers from the two curves",trials)
rank,hits = certify(M,trials)
print("rank",rank,"completed (gap center, representations)",hits)
assert hits==[(13,3),(58,3)]

def gaps(E):
    return sorted(abs(i-j) for i,j in combinations(E,2))

assert gaps(levels)==sorted(trials+[a for a,b in hits])
assert len(set(map(sum,comb_rep(levels,3))))==56
assert sorted((set(mass(levels,first))|set(mass(levels,second)))-{0})==trials
reflected = (0,1,4,23,32,71)
for v in (first,third):
    assert mass(levels,v)==mass(reflected,v)
assert first[3]==0  # also no leaf in the cross amplitude
common = sorted((set(mass(levels,first))|set(mass(levels,third)))-{0})
r,candidates = labels(D,common,0)
assert len(common)==12 and r==7 and max(map(len,candidates))==2
print("ambiguous",len(common),"rank",r,"largest unseen representation count",max(map(len,candidates)))
for E in (levels,reflected):
    print("unseen",sorted((Counter(gaps(E))-Counter(common)).elements()),"sum of squared gaps",sum(x*x for x in gaps(E)))
assert sum(x*x for x in gaps(levels))-sum(x*x for x in gaps(reflected))==360
print("OK")
# Independent single-curve example. Exact denominator scaling, larger precision.
print("ONE DISJOINT HERMITIAN PAIR")
B,A,H = 10**410,10**365,5000
N = 15
denom = [H**(2*l)*factorial(2*l) for l in range(120)]
cosine.cache_clear()
assert H>57*72 and factorial(240)>B

def signed_weights(E,ambiguous):
    p = (2,1,1,1,1,1)
    if ambiguous:
        u,v = (0,0,1,-2,1,0),(1,1,1,0,-1,-3)
    else:
        u,v = (0,1,1,-3,1,0),(1,1,1,0,-2,-2)
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    assert dot(p,u)==dot(p,v)==dot(u,v)==0
    ans = defaultdict(F)
    for z in (u,v):
        for i in range(D):
            for j in range(D):
                ans[abs(E[i]-E[j])] += F(p[i]*p[j]*z[i]*z[j],dot(p,p)*dot(z,z))
    assert sum(ans.values())==0 and sum(map(abs,ans.values()))<=2
    return {k:v for k,v in ans.items() if v}

def signed_meter():
    a = signed_weights(levels,False)
    y = []
    for j in range(1,58):
        t = sum(c*cosine(j*k) for k,c in a.items())
        s = t.numerator//t.denominator
        assert 0<s<B//4
        y.append(F(2*s*(B-s),D*B*B))
    return y

def signed_read(data):
    t = [None]+[B-upper(c) for c in data]  # smaller root
    def even(j):
        return t[29+j]+t[29-j]
    return [2*even(j)-even(j+1)-even(j-1) for j in range(28)]  # scale 4B

def signed_certify(M,g):
    y = [cosine(i)*A//B for i in g]
    assert F(1,10**16)+F(2,A)<F(2,4*H**2*10**8)
    assert all(1<=i<=71 for i in g)
    ratios = []
    for i,a in enumerate(y):
        p = [1]
        for j,b in enumerate(y):
            if j!=i:
                p = linear(p,b)
        # twice the measured functional on P*T_j, scaled by 4B
        L = [sum(c*(M[k+j]+M[abs(k-j)]) for k,c in enumerate(p)) for j in range(N+1)]
        T = [1,a]
        for j in range(2,N+1):
            T.append(2*a*T[-1]-A**2*T[-2])
        err = max(abs(L[j]*A**j-L[0]*T[j])*A**(N-j) for j in range(N+1))
        left = abs(L[0])*A**N
        right = (2*10**16)**N*(err+8*3600*sum(map(abs,p))*A**N)
        assert left>right
        ratios.append(left//right)
    print("signed certificates",len(ratios),"min ratio floor has",len(str(min(ratios))),"digits")
    return complete(D,g,F(2,10**8))

M = signed_read(signed_meter())
g = propose(M[:27])
print("trial centers from one curve",g)
rank,hits = signed_certify(M,g)
print("rank",rank,"completed (gap center, representations)",hits)
assert g==trials and hits==[(13,3),(58,3)]
a = signed_weights(levels,True)
assert a==signed_weights(reflected,True) and sorted(set(a)-{0})==common
assert sorted(set(signed_weights(levels,False))-{0})==trials
print("same signed signal, hence identical squared commutator at every time")
print("OK")
# Exhaustive small graph tests. Only the evaluator knows the deleted pairs.
counts = []
for d in range(4,8):
    pool = gaps([4**i for i in range(d)])
    count = 0
    for q in range(d-3):
        for loss in combinations(pool,q):
            take = [t for t in pool if t not in loss]
            assert [a for a,b in complete(d,take)[1]]==list(loss)
            count += 1
    counts.append(count)
print("all admissible deletion masks D=4,5,6,7",counts)
# Passing counts alone fails in an arithmetic progression with extra triangles.
try:
    labels(5,list(range(1,11)),0)
except AssertionError:
    print("excess triangle relations rejected")
else:
    raise RuntimeError("rank rejection failed")
for d in range(4,17):
    m = d-3
    x,y,z = [1,1,2]+[1]*m, [-4,2,1]+[0]*m, [0,m,-2*m]+[3]*m
    def dot(a,b):
        return sum(p*q for p,q in zip(a,b))
    assert dot(x,y)==dot(y,z)==dot(x,z)==0 and x[1]*y[1]==x[2]*y[2]
    p = [4,1,16]+[4**j for j in range(3,d)]
    f = [13]+p[1:]
    def support(r):
        return sorted(abs(r[i]-r[j]) for i,j in combinations(range(d),2)
                      if y[i]*y[j]*dot(z,z)+z[i]*z[j]*dot(y,y)!=0)
    assert support(p)==support(f) and len(support(f))==d*(d-1)//2-m
    assert gaps(p)!=gaps(f)
    labels(d,support(p),0)
print("degree-two reflections D=4..16 OK")
