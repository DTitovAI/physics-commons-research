"""Exact finite checks of both interpolation and integer lifting. Standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random

def tent(s,z):
    return {i:F(s-abs(i-z),s*s) for i in range(z-s+1,z+s)}
def child(s,z):
    p=z//(2*s)*(2*s)
    return {z:F(1)} if p==z else {p:F(1,2),p+2*s:F(1,2)}
def marginal(s,z):
    u=defaultdict(F,tent(s,z))
    v=defaultdict(F)
    for t,a in child(s,z).items():
        for x,b in tent(2*s,t).items():v[x]+=a*b
    h=defaultdict(F)
    b=0
    for x in range(z-3*s,z+3*s+1):
        b+=u[x]-v[x]
        h[x]=b
    assert b==0 and sum(h.values())==0
    return u,v,h
for s in (1,2,4,8,16):
    for x,y in product((-s,0),repeat=2):
        u,v,h=marginal(s,x)
        w,t,g=marginal(s,y)
        for i,j in product(range(x-3*s,x+3*s+1),range(y-3*s,y+3*s+1)):
            assert (h[i]-h[i-1])*w[j]+v[i]*(g[j]-g[j-1])==u[i]*w[j]-v[i]*t[j]
print("divergence and zero spatial sum: 5 meshes x 4 alignments")
# Integer edge relation (6) on a finite periodic array with asymmetric traffic.
rng=Random(6508)
L,M=5,8
D=list(product(range(L),repeat=2))
def move(z,j,k):
    t=list(z)
    t[j]=(t[j]+k)%L
    return tuple(t)
G={(z,j):rng.randint(-4,4) for z in D for j in (0,1)}
arrivals={z:[] for z in D}
B=defaultdict(lambda:[0,0])
S=defaultdict(lambda:[0,0])
for (z,j),x in G.items():
    a=move(z,j,1)
    target=z if x>0 else a
    origin=a if x>0 else z
    arrivals[target].extend([(origin,(z,j),1 if x>0 else -1)]*abs(x))
for z in D:
    kept=M*M-sum(max(-G[z,j],0)+max(G[move(z,j,-1),j],0) for j in (0,1))
    arrivals[z]+= [(z,None,0)]*kept
    size=M*M+sum(G[z,j]-G[move(z,j,-1),j] for j in (0,1))
    assert len(arrivals[z])==size
    for i,(origin,edge,sign) in enumerate(arrivals[z]):
        for j in (0,1):
            offset=F((j+1)*(2*i-size+1),size)
            S[origin][j]+=offset
            if edge:
                B[edge][j]+=sign*offset
                if edge[1]==j:S[origin][j]-=M*sign
for z in D:
    for j in (0,1):
        center=-M*(min(G[z,j],0)+max(G[move(z,j,-1),j],0))
        assert S[z][j]==center-sum(B[z,l][j]-B[move(z,l,-1),l][j] for l in (0,1))
print("signed edge identity: all 25 cells, both coordinates")
# Finite Fourier folding for translated labels, using one-dimensional slices.
import cmath
from math import pi
for m in [2,4,8]:
    x=[rng.randrange(-5,6) for _ in range(L*m)]
    for k in range(L*m):
        w=2*pi*k/(L*m)
        direct=sum(cmath.exp(-1j*w*i)*a for i,a in enumerate(x))/(L*m)
        folded=sum(cmath.exp(-1j*w*r)*sum(x[m*z+r]*cmath.exp(-1j*w*m*z)
                     for z in range(L))/L for r in range(m))/m
        assert abs(direct-folded)<1e-12
print("Fourier folding: 3 label widths, all finite modes")
