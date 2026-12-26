"""Small checks for the routed entropy criterion. Python 3 standard library."""
from collections import Counter
from itertools import combinations
from math import sin, log, exp, sqrt, pi
if not __debug__:
    raise RuntimeError("enable assertions")

def layout(L,k,one=False):
    V={(i,j) for i in range(L) for j in range(L)}
    edge=lambda a,b: tuple(sorted((a,b)))
    E={edge(a,b) for a in V for b in [(a[0]+1,a[1]),(a[0],a[1]+1)] if b in V}
    caps=[{(i,j) for j in range(L) if min(j,L-j-1)<k} for i in range(L)]
    steps=[] if one else list(caps)
    steps.extend([{a} for a in sorted(V if one else V-set.union(*caps))])
    assert not one or k==1
    P=set()
    usage=Counter()
    for C in steps:
        assert C and not P&C
        B={a for a in P if any(edge(a,b) in E for b in C)}
        root=min(C)
        if one and root[1]==L-1:
            B.add((root[0],0))
        assert B<=P
        for a in C|B:
            i,j=a
            for axis in (0,1):
                while (i,j)[axis]!=root[axis]:
                    old=(i,j)
                    if axis==0:i+=1 if root[0]>i else -1
                    else:j+=1 if root[1]>j else -1
                    e=edge(old,(i,j))
                    assert e in E
                    usage[e]+=1+(a in B)
        def S(X):
            # Rephase references locally and apply Hadamard to arrivals.
            # The row graph is a clique of references with matched leaves.
            nn=sum((i in X)!=(j in X) for i,j in E)
            for c in caps:
                if not c&X or c<=X:continue
                i=next(iter(c))[0]
                adjacent={j:set(range(k))-{j}|{L-1-j} for j in range(k)}
                adjacent.update({L-1-j:{j} for j in range(k)})
                basis={}
                for _,j in c&X:
                    mask=sum(1<<b for b in adjacent[j] if (i,b) not in X)
                    while mask:
                        key=mask.bit_length()
                        if key not in basis:
                            basis[key]=mask
                            break
                        mask^=basis[key]
                nn+=len(basis)
            return nn
        assert S(P)+S(B|C)-S(B)-S(P|C)==0
        if one and L>=3 and root==(0,L-1):
            wrong=B-{(0,0)}
            assert S(P)+S(wrong|C)-S(wrong)-S(P|C)==2
        if k>1:assert all(not c&C or c<=C for c in caps)
        P.update(C)
    assert P==V and max(usage.values())<=(4 if one else 6*k+2)

def half(L):
    v=range(L*L)
    edges=[(i,j) for i,j in combinations(v,2) if j-i==L or j==i+1 and j%L]
    lo=2*L*L
    for part in combinations(v,L*L//2):
        P=set(part)
        cut=sum((i in P)!=(j in P) for i,j in edges)
        extra=sum((i in P)!=(i+L-1 in P) for i in range(0,L*L,L))
        assert 2*cut>=L and extra<=cut
        lo=min(lo,cut)
    return lo

def evolve(L):
    # Direct many-spin hopping in the full occupation basis. The initial
    # amplitudes label all words differently. No exterior-power evaluation.
    N=1<<L
    transitions=[]
    for x in range(N):
        for j in range(1,L):
            if ((x>>j)^(x>>(j-1)))&1:
                transitions.append((x,x^(3<<(j-1)),sqrt(j*(L-j))/L))
    v=[complex(x+1,(x*x+1)%31)/N for x in range(N)]
    w=v[:]
    steps=4*L
    for _ in range(steps):
        term=w[:]
        for n in range(1,25):
            u=[0j]*N
            for x,y,h in transitions:u[y]+=h*term[x]
            a=-1j*pi*L/(2*n*steps)
            term=[a*q for q in u]
            w=[s+t for s,t in zip(w,term)]
    # A word with exactly two excitations detects an omitted reversal sign.
    assert abs(w[3<<(L-2)]-v[3]*(-1j)**(2*(L-1)))>1.e-4
    for x in range(N):
        m=bin(x).count("1")
        y=int(format(x,'0%db'%L)[::-1],2)
        assert abs(w[y]-v[x]*(-1j)**(m*(L-1))*(-1)**(m*(m-1)//2))<1.e-10
    assert abs(sin((L+.5)*pi/2)**2-.5)<1.e-13

for L in range(2,18):
    for k in range(1,L//2+1):layout(L,k)
    layout(L,1,True)
print("Grid layouts and edge counts passed for L=2..17, all k, and singleton order.")
print("Minimum balanced edge cuts for L=2,3,4:",[half(n) for n in (2,3,4)])
for L in range(2,9):evolve(L)
print("Full-basis hopping evolution and reversal phases passed for L=2..8 (tolerance 1e-10).")
theta=.001
x=sin(theta)**2
h=-2*(x*log(x)+(1-x)*log(1-x))
eps=.01
assert 0<1-exp(-h)<=eps**2*(1-eps**2/4)
print("Extra pair at angle 0.001 passes the nonzero-error test at epsilon 0.01.")
