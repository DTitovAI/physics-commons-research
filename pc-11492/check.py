"""Exact 2D label, phase and scaling checks. Relabel by birth order."""
from itertools import product
from math import factorial
from fractions import Fraction as Q
assert __debug__
def add(v,w):return (v[0]+w[0],v[1]+w[1])
def sub(v,w):return (v[0]-w[0],v[1]-w[1])
def mul(a,v):return (a*v[0],a*v[1])
def dot(v,w):return v[0]*w[0]+v[1]*w[1]
def perp(v):return (v[1],-v[0])
zero=(0,0)
def anc(p,i,t):
    while i>t:
        i=p[i]
    return i

def phase(final,p,vel,s):
    k=list(final)
    z=0
    for r in range(len(p)-1,0,-1):
        z+=s[r]*sum(dot(k[t],vel[t]) for t in range(r+1))
        k[p[r]]=add(k[p[r]],k[r])
    return z

trees=pairs=0
for n in range(1,7):
    # n old births and a prospective additional child.
    assert Q(n,factorial(n))==Q(1,factorial(n-1))
    assert Q(1)-Q(n,2)-2==-Q(3,2)-Q(n-1,2)
    assert Q(1)-Q(n,2)-Q(3,2)+1==-Q(n-1,2)
    for par in product(*(range(i) for i in range(1,n+1))):
        p=(0,)+par
        trees+=1
        s=[0]+[r*r+2 for r in range(1,n+1)]
        k=[zero]*(n+1)
        v=[(2,3)]
        for t in range(1,n+1):
            q=(t,2*t*t+3)
            k[t]=q
            k[p[t]]=sub(k[p[t]],q)
            v.append(add(v[p[t]],perp(q)))
            assert sum(dot(x,y) for x,y in zip(k,v))==0
        for j in range(n+1):
            for i in range(j):
                pairs+=1
                index=[(anc(p,j,t),anc(p,i,t)) for t in range(1,n+1)]
                y=zero
                for t,(u,w) in enumerate(index,1):
                    y=add(y,mul(s[t],sub(v[u],v[w])))
                # Younger edge increment enters with exactly the remaining age.
                assert sum(s[t] for t,(u,w) in enumerate(index,1) if u==j and w!=j)==sum(s[j:])
                direction=(7,-4)
                test=k[:]
                test[j]=add(test[j],direction)
                test[i]=sub(test[i],direction)
                assert phase(test,p,v,s)-phase(k,p,v,s)==dot(direction,y)
# The two last velocities can differ while total displacement vanishes.
v0,v1,v2=zero,(0,1),(0,-1)
assert v1!=v2 and add(sub(v1,v0),sub(v2,v0))==zero
print(trees,'ordered-parent trees and',pairs,'ancestor comparisons checked.')
print('Split factors, time powers and a cancellation missed by endpoint velocities verified.')
