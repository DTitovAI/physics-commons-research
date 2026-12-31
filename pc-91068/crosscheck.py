"""Redundant rational checks for PC-91068. No external modules."""
from pathlib import Path
import runpy
from fractions import Fraction as Q
from math import comb
f=runpy.run_path(str(Path(__file__).with_name('check.py')))
if not __debug__:raise RuntimeError('Enable assertions.')
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def T(x):return list(zip(*x))
def mul(x,y):return [[dot(r,c) for c in T(y)] for r in x]
def cs(q):return (1-q*q)/(1+q*q),2*q/(1+q*q)
def Z(c,s):return [[c,-s,0],[s,c,0],[0,0,1]]
def Y(c,s):return [[c,0,s],[0,1,0],[-s,0,c]]
def tensors(R):
    a,b,n=T(R)
    D=[[x*y-u*v for y,v in zip(a,b)] for x,u in zip(a,b)]
    E=[[x*v+u*y for y,v in zip(a,b)] for x,u in zip(a,b)]
    C=[D[i][j]*n[k]+D[i][k]*n[j]+D[j][k]*n[i]
       for i in range(3) for j in range(3) for k in range(3)]
    return sum(D,[]),sum(E,[]),C
D,E,C=tensors(Z(1,0))
for i in range(1,39):
    a,b=cs(Q(i,9))
    c,d=cs(Q(11-i,6))
    t,s=cs(Q(i-13,7))
    if i==38:t,s=Q(-1),Q(0)
    U,V,W=tensors(mul(mul(Z(a,b),Y(t,s)),Z(c,d)))
    x,y=2*(a*c-b*d)**2-1,2*(a*c+b*d)**2-1
    kernel=5*Q(dot(U,D)+dot(V,E),2)+7*Q(dot(C,W),6)
    assert kernel==(21*t-4)*(1+t)**2*x/4+(21*t+14)*(1-t)**2*y/4
    u,v,e,w=[Q(dot(j,k),2) for j,k in ((U,D),(V,E),(U,E),(V,D))]
    B=f['basis'](t,x,y)
    assert B[7]-B[8]==u*v+e*w
    assert B[11]==t*t*(u*u-(e*e+w*w)/2)
    assert B[5]==t*(u*u+(e*e+w*w)/2)
    assert B[9]+B[10]==t*(u*u-(e*e+w*w)/2)-B[5]+t*(1+6*t*t)/8
    assert B[9]-B[10]==t*(u*v+e*w)
print('Direct tensor identities:' ,38)
def weights(d,x):
    return [comb(d,k)*(1+x)**k*(1-x)**(d-k) for k in range(d+1)]
def sample(mat,t,w):
    return dot(weights(21,t),[dot(row,weights(4,w)) for row in mat])
def half(v):
    d=len(v)-1
    return [sum(comb(k,j)*v[j] for j in range(k+1))<<(d-k) for k in range(d+1)]
def split(m,axis,right):
    if axis:m=T(m)
    r=[half(v[::-1])[::-1] if right else half(v) for v in m]
    return T(r) if axis else r
def inspect(block,d=0):
    p,g,h=block
    if min(map(min,p))>0 or max(map(max,g))<0 or max(map(max,h))<0:return 1
    assert d<68
    return sum(inspect([split(mat,d%2,side) for mat in block],d+1) for side in [0,1])
for n in [17]:
    for switch in [0,1]:
        block=list(f['coeff'](n,switch))
        ratios=[None]*3
        for i in range(22):
            t=Q(i-10,13)
            for j in range(5):
                w=Q(j-2,2)
                for k,exact in enumerate(f['values'](n,switch,t,w)):
                    y=sample(block[k],t,w)
                    if not exact:assert not y
                    else:
                        if not ratios[k]:ratios[k]=y/exact
                        assert ratios[k]>0 and y==exact*ratios[k]
        print(n,'swap',switch,'second grid 22 x 5, reverse split leaves',inspect(block))
