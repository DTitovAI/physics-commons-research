"""Independent boundary and time tests. Python standard library."""
from itertools import product
from math import exp, log, tanh, atanh, isclose
from random import Random

rng=Random(4164)
edges=[(0,1),(0,3),(1,4),(1,2),(2,5),(3,4),(4,5),(2,6),(3,7),(5,8)]
def field(x,I,h):
    w={1:0.,-1:0.}
    for seq in product((-1,1),repeat=len(I)):
        a=dict(zip(I,seq))
        w[a[x]]+=exp(sum(h[u]*a[u] for u in I)+sum(K[i,j]*a[i]*a[j] for i,j in edges if i in a and j in a))
    return .5*log(w[1]/w[-1])

def recursive(x,I,h):
    J=I-{x}
    g=h.copy()
    for y in J:g[y]-=K.get((x,y),0)
    res=h[x]
    for y in sorted(J):
        k=K.get((x,y),0)
        if k:
            g[y]+=k
            res+=atanh(tanh(k)*tanh(recursive(y,J,g)))
            g[y]+=k
    return res

def bound(x,I):
    return sum(2*abs(K[x,y]) for y in range(6,9) if (x,y) in K)+sum(
         abs(tanh(K[x,y]))*bound(y,I-{x}) for y in I if (x,y) in K)
def hfield(I,pins):
    return {x:sum(K.get((x,y),0)*s for y,s in pins.items()) for x in I}
m=0
wrong=0
for trial in range(30):
    K={}
    for i,j in edges:
        K[i,j]=K[j,i]=rng.uniform(-1.5,1.5)
    for pinned in (False,True):
        I=set(range(6))
        if pinned:I.remove(4)
        res=[]
        for seq in product((-1,1),repeat=3):
            pins=dict(zip(range(6,9),seq))
            if pinned:pins[4]=-1
            h=hfield(I,pins)
            a=field(0,I,h)
            assert abs(a-recursive(0,I,h))<2e-12
            res.append(a)
            m+=1
        w=bound(0,I)
        assert max(res)-min(res)<=w+1e-11
        wrong+=int(max(res)-min(res)>.5*w+1e-11)
assert wrong
print("Pinned and unpinned exact-enumeration comparisons",m)
print("Violations with the last-edge factor two dropped",wrong,"of",60)
# Squaring and integrating a local slope alone does not give a limit.
# a(t)=sin(log(1+t)) has integral of slope squared <=1, and both signs recur.
from math import pi,sin
for j in range(20):
    assert abs(sin(log(1+(exp((2*j+.5)*pi)-1)))-1)<1e-12
    assert abs(sin(log(1+(exp((2*j+1.5)*pi)-1)))+1)<1e-12
print("Scalar slow drift control, alternating excursions",40)
