"""Second exact verifier via interior interpolation and positive half-line coefficients.
No imports from the primary verifier. Python 3.9+ with assertions enabled.
"""
from fractions import Fraction as R
from itertools import product
from functools import lru_cache
from pathlib import Path
from math import comb
import json

if not __debug__:raise RuntimeError("Assertions required")
table=json.loads(Path(__file__).with_name("coeffs.json").read_text())
H=table['scale']
assert H==10**6 and len(table['odd'])==2
def parse(key,top):
    out=[]
    for i,j,k,z in table[key]:
        assert all(type(t)==int for t in (i,j,k,z))
        assert 0<=i<=(4 if key=='F' else 3) and abs(j)<=2 and abs(k)<=top
        if key=='F' and i==0:assert j==k==0
        out.append((i,j,k,z))
    return out
F=parse('F',1)
G=parse('G',2)
gam=R(4,5)
# Use variables x=X/6, tan(half-angle in a quadrant)=p/8 and q/8.
# Evaluate at the strictly interior grid 1:5 x 1:7 x 1:7.
@lru_cache(None)
def waves(p,rot):
    d=64+p*p
    C,S=64-p*p,16*p
    for _ in range(rot):C,S=-S,C
    # Integer numerators with common denominator d^2
    t={0:d*d,1:C*d,-1:S*d,2:C*C-S*S,-2:2*C*S}
    return d,t
def at(X,p,q,m,n):
    x=R(X,6)
    u=2*x-1
    d,A=waves(p,m)
    e,B=waves(q,n)
    c=R(A[1],d*d)
    s=R(A[-1],d*d)
    a=R(B[1],e*e)
    b=R(B[-1],e*e)
    # Per-site angular speeds in the limit, before differencing.
    near=-x+2*(1-x)*c
    far=-(1-x)+2*x*c
    edge=2*x*a
    speed=2*x*(1-x)*s
    power=[(X-3)**k*3**(3-k) for k in range(4)]
    def val(poly):
        value=du=dp=dq=dqq=const=0
        for i,j,k,z in poly:
            if poly is F and i==0:
                const+=z
                continue
            l=i-1 if poly is F else i
            w=z*power[l]
            base=w*A[j]*B[k]
            value+=base
            if l:du+=z*l*power[l-1]*A[j]*B[k]
            dp-=j*w*A[-j]*B[k]
            dq-=k*w*A[j]*B[-k]
            dqq-=k*k*base
        den=27*d*d*e*e
        drift=(2*speed*du+(near-far)*dp+(edge-near)*dq+gam*x*dqq/2)/den
        if poly is F:
            return const+x*value/den,speed*value/den+x*drift
        return R(value,den),drift
    f,df=val(F)
    _,dg=val(G)
    offset=u*table['odd'][0]+u**3*table['odd'][1]
    left=(df+(2*x*b-2*gam*x)*f)/x+2*gam*H-H//100
    right=f+dg+offset-H-H//100
    out=[]
    for y in (left,right):
        scaled=y*5*6**4*d**3*e**3
        assert scaled.denominator==1
        out.append(int(scaled))
    return out

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

@lru_cache(None)
def interp(size,width):
    # Lagrange numerators with variable t in [0,1], data at width*t=i.
    columns=[]
    for i in range(1,size+1):
        a=[1]
        for j in range(1,size+1):
            if i!=j:a=mul(a,[-j,width])
        columns.append([v*(-1)**(size-i)*comb(size-1,i-1) for v in a])
    return list(zip(*columns))

@lru_cache(None)
def project(size):
    # Coefficients of (1+r)^degree P(r/(1+r)), preserving the sign.
    return [[comb(size-1-j,i-j) if i>=j else 0 for j in range(size)] for i in range(size)]

def apply(A,z):
    return [sum(c*x for c,x in zip(row,z)) for row in A]
def along(V,axis,A):
    step=(49,7,1)[axis]
    n=len(A)
    out=V.copy()
    for a in range(0,len(V),step*n):
        for k in range(a,a+step):
            out[k:k+n*step:step]=apply(A,V[k:k+n*step:step])
    return out

def certify(V):
    # Transform first, then subdivide directly in the nonnegative r variable.
    # Left half substitutes r/(2+r), right half substitutes 1+2*r.
    for ax,n in enumerate((5,7,7)):
        V=along(V,ax,interp(n,6 if ax==0 else 8))
        V=along(V,ax,project(n))
    stack=[(V,0)]
    leaves=depth=0
    while stack:
        p,h=stack.pop()
        if min(p)>0:
            leaves+=1
            depth=max(depth,h)
        else:
            assert h<36 and p[0]>0 and p[-1]>0
            ax=(2,0,1)[h%3]
            d=(4,6,6)[ax]
            L=[[2**(d-i)*comb(d-j,i-j) if j<=i else 0 for j in range(d+1)] for i in range(d+1)]
            Rmat=[[2**i*comb(j,i) for j in range(d+1)] for i in range(d+1)]
            for mat in (L,Rmat):
                stack.append((along(p,ax,mat),h+1))
    return leaves,depth

if __name__=='__main__':
    stats=[[],[]]
    for m,n in product(range(4),repeat=2):
        pairs=[at(i,j,k,m,n) for i,j,k in product(range(1,6),range(1,8),range(1,8))]
        for b in (0,1):
            stats[b].append(certify([v[b] for v in pairs]))
    for name,records in zip(('Q','W'),stats):
        print(name, 'quadrants',len(records),'leaves',sum(t[0] for t in records),'max depth',max(t[1] for t in records))
    print('Exact interior interpolation and orthant test passed.')
