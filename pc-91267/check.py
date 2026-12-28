"""Exact finite tests for the moving-order argument. No external dependencies."""
from fractions import Fraction as Q
from itertools import product,combinations
from math import isqrt
from collections import Counter
if not __debug__:
    raise SystemExit("Use normal Python with assertions.")
def ac(x):
    c=Counter()
    for v,a in x.items():
        for w,b in x.items():
            c[tuple(i-j for i,j in zip(v,w))]+=a*b
    return c
def projected(H):
    return {(h,):isqrt(h)*m for h,m in H.items()}
# The obstruction from Section 6 of issue 12356.
P,Q0={1:32,49:8,64:1},{1:8,16:14,64:4}
assert ac(projected(P))==ac(projected(Q0))
assert sum(h*m for h,m in P.items())==sum(h*m for h,m in Q0.items())==488
assert sum(Q(m,h) for h,m in P.items())!=sum(Q(m,h) for h,m in Q0.items())
print("Projected ambiguity at mass 488, inverse weights distinct")
# Treat only the exposed face, allowing artificial multiplicities.
def face(h):
    u,v,s,t=h
    return 8*u*s,4*v*7*t,4*v*s*8+u*7*t
def mixed(h):
    u,v,s,t=h
    return 4*v*s*8,u*7*t
u,v=(64,7,1,8),(16,28,4,2)
assert face(u)==face(v) and mixed(u)==mixed(v)[::-1]
def poly(h):
    out=Counter()
    for j,(a,b) in enumerate([(1,-1),(16,-1),(64,196),(49,196)]):
        for i in range(h[j]):
            out[a,b,100*j+i]=isqrt(a)
    return ac(out)
def edge(w):
    return {x:n for (h,b,x),n in w.items() if h==-48 and b==-197}
assert sum(edge(poly(u)).values())==sum(edge(poly(v)).values())
assert edge(poly(u))!=edge(poly(v))
assert 16*1*196==64*49
print("Mixed-product swap after dropping time detected:",mixed(u),mixed(v))
# Derivative identity: prescribe the endpoints, solve for the unique gap
# from the equality of logarithmic derivative increments.
total=0
for A,B,a,m,H in product(range(1,9),range(1,9),range(1,13),range(-4,0),range(1,5)):
    b=A+B-a
    if b<=0 or a==A:continue
    G=(Q(m,A)-Q(H,B)-Q(m,a)+Q(H,b))/(Q(1,a)+Q(1,b))
    assert G==Q((a-A)*(a*A*H+b*B*m),(A+B)*A*B)
    assert Q(m+G,a)-Q(m,A)==Q(H-G,b)-Q(H,B)
    if G>0:assert (a>A)==(Q(a*A,b*B)>Q(-m,H))
    total+=1
print("Exact gap identities",total)
# Test ties and monotonicity directly on configurations with repeated slopes.
pts=[(a,b) for a in [1,4,9] for b in [-3,0,4]]
count=0
for subset in combinations(pts,5):
    L=sorted({Q(b-d,a-c) for (a,b),(c,d) in combinations(subset,2) if a!=c})
    order=[L[0]-1]+[(r+s)/2 for r,s in zip(L,L[1:])]+[L[-1]+1]
    mins=[];maxs=[]
    for k in order:
        key=lambda p:p[1]-k*p[0]
        mins.append(min(subset,key=key)[0])
        maxs.append(max(subset,key=key)[0])
    assert mins==sorted(mins) and maxs==sorted(maxs,reverse=True)
    count+=1
print("Moving orders including simultaneous ties",count)
