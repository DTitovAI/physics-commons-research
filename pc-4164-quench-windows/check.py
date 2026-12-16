"""Exact checks for a signed block. Factors 2^(integer times spin product)."""
from fractions import Fraction as Q
from itertools import product
from math import prod, log

n = 6
states = list(product([-1,1],repeat=n))
edges = [(0,1,1),(0,3,-2),(1,2,2),(1,4,1),(2,5,-1),(3,4,1),(4,5,2)]
fields = [1,-1,2,0,-2,1]

def norm(w):
    z = sum(w.values())
    return {a:v/z for a,v in w.items()}

def energy(a):
    return sum(k*a[i]*a[j] for i,j,k in edges)+sum(x*y for x,y in zip(a,fields))
def flip(a,i):
    return a[:i]+(-a[i],)+a[i+1:]
def tv(l,p):
    return sum(abs(l[a]-p[a]) for a in l)/2
def kl(l,p):
    return sum(float(v)*log(float(v/p[a])) for a,v in l.items() if v)
def step(l,p,i):
    return {a:(l[a]+l[flip(a,i)])*p[a]/(p[a]+p[flip(a,i)]) for a in l}

pi = norm({a:Q(2)**energy(a) for a in states})
u = max(sum(abs(k) for i,j,k in edges if i<cut<=j) for cut in range(n))
v = max(abs(fields[i])+sum(abs(k) for j,h,k in edges if i in (j,h)) for i in range(n))
C = 2*2**(4*u+2*v)
seen = set()
ratio = Q(0)
for a,b in product(states,repeat=2):
    for i in range(n):
        if a[i]==b[i]:
            continue
        z,w=b[:i]+a[i:],a[:i]+b[i:]
        assert (w[:i]+z[i:], z[:i]+w[i:]) == (a,b)
        assert (i,z,w) not in seen
        seen.add((i,z,w))
        ratio=max(ratio,pi[a]*pi[b]/(pi[z]*pi[w]))
        assert ratio<=2**(4*u)
        assert pi[flip(z,i)]/(pi[z]+pi[flip(z,i)])>=Q(1,2*2**(2*v))
assert ratio>2**(2*u), "check should detect a halved cut cost"
print("Ordered pairs",len(states)**2,"directed flip records",len(seen))
print("Exact peak ratio",ratio,"bound",2**(4*u),"half exponent fails",ratio>2**(2*u))

def split_kl(mu,B):
    outside=sorted(set(range(n))-set(B))
    groups={}
    for z in states:
        groups.setdefault(tuple(z[i] for i in outside),[]).append(z)
    ans=0
    for G in groups.values():
        w=sum(mu[a] for a in G)
        if w:
            ans+=float(w)*kl(norm({a:mu[a] for a in G}),norm({a:pi[a] for a in G}))
    return ans

cnt=0
for k in range(1,17):
    mu=norm({a:Q(1+(k*j*j+7*j+3*k)%29) for j,a in enumerate(states)})
    rhs=Q(0)
    for i in range(n):
        nu=step(mu,pi,i)
        lhs=sum(pi[a]*pi[flip(a,i)]/(pi[a]+pi[flip(a,i)])*
                abs(mu[a]/pi[a]-mu[flip(a,i)]/pi[flip(a,i)]) for a in states)/2
        assert lhs==tv(mu,nu)
        loss=sum(float(mu[a]-nu[a])*log(float(mu[a]/pi[a])) for a in states)
        assert loss+1e-11>=4*float(lhs)**2
        rhs+=lhs
    assert tv(mu,pi)<=C*rhs
    for i in range(1,n):
        cost=sum(abs(t) for u1,u2,t in edges if u1<i<=u2)*log(2)
        assert kl(mu,pi)<=split_kl(mu,range(i))+split_kl(mu,range(i,n))+6*cost+1e-11
        cnt+=1
print("TV pair identities",16*n,"two-block entropy checks",cnt)

# Control for a dependence on exterior spins invisible to one-site marginals.
mu={(a,b):Q(1,4)+Q(a*b,8) for a,b in product([-1,1],repeat=2)}
flat={z:Q(1,4) for z in mu}
assert sum(mu[a,b] for a,b in mu if a==1)==Q(1,2)
assert tv(mu,flat)==Q(1,4)
print("Exterior control: one-site error 0, joint TV",tv(mu,flat))
