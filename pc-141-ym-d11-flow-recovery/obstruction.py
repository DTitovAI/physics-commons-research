"""Exact finite moment matching and checks on the one-plane reduction."""
import json
from fractions import Fraction as F
from math import prod, comb, sin, cos, pi
for K in range(25):
    points=[l*l for l in range(1,K+3)]
    v=[F(1,prod(x-y for y in points if y!=x)) for x in points]
    scale=2*max(map(abs,v))
    plus=[1+c/scale for c in v]
    minus=[1-c/scale for c in v]
    assert min(plus+minus)>=F(1,2)
    for j in range(K+2):
        value=sum((a-b)*x**j for a,b,x in zip(plus,minus,points))
        assert value==(0 if j<=K else 2/scale)
    # Match the first K+1 scaled differences and recover the sampled interval.
    s=[F((i-4)**5+2*i,19) for i in range(K+1)]
    c=[sum((-1)**(j-i)*comb(j,i)*s[i] for i in range(j+1)) for j in range(K+1)]
    assert s==[sum(comb(n,j)*c[j] for j in range(n+1)) for n in range(K+1)]
for n in (11,32,75):
    h=1/n
    theta=[h*.8*sin(2*pi*i*h)+h*.3*cos(6*pi*i*h) for i in range(n)]
    b=[(theta[(i+1)%n]-theta[i])/h**2 for i in range(n)]
    q=[sin(h*h*x)/h**2 for x in b]
    velocity=[q[i]-q[i-1] for i in range(n)]
    lhs=[(velocity[(i+1)%n]-velocity[i])/h**2 for i in range(n)]
    rhs=[(q[(i+1)%n]+q[i-1]-2*q[i])/h**2 for i in range(n)]
    assert max(abs(a-bb) for a,bb in zip(lhs,rhs))<1e-8
    assert sum(x*y for x,y in zip(q,rhs))<0
print(json.dumps(dict(exact_orders=[0,24],positive_weights=True,first_unmatched_verified=True,flow_sizes=[11,32,75])))
