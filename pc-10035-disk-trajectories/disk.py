"""Finite Euler jet calculation in the disk. Only Python standard library."""
from fractions import Fraction as F
from collections import defaultdict
from math import factorial
from itertools import product

# Polynomials over Q in z, w (formal conjugate of z), b.
def join(*terms):
    ans=defaultdict(F)
    for poly in terms:
        for m,v in poly.items():
            ans[m]+=v
    return {m:v for m,v in ans.items() if v}

def mul(*factors):
    out={(0,0,0):F(1)}
    for p in factors:
        new=defaultdict(F)
        for (x,y,b),v in out.items():
            for (i,j,k),u in p.items():
                new[x+i,y+j,b+k]+=u*v
        out=join(new)
    return out

def scale(f,p):
    return {k:v*f for k,v in p.items() if v*f}

def partial(p,col):
    ans={}
    for m,v in p.items():
        if m[col]:
            t=list(m)
            t[col]-=1
            ans[tuple(t)]=m[col]*v
    return ans

def inverse(p):
    # Harmonic correction on zw=1, checked directly.
    q=defaultdict(F)
    for (i,j,b),v in p.items():
        a=v/(4*(i+1)*(j+1))
        q[i+1,j+1,b]+=a
        q[max(i-j,0),max(j-i,0),b]-=a
    q=join(q)
    assert scale(4,partial(partial(q,0),1))==p
    boundary=defaultdict(F)
    for (i,j,b),v in q.items():
        boundary[i-j,b]+=v
    assert not any(boundary.values())
    return q

def compose(p,z,w,n):
    one={(0,0,0):F(1)}
    cache={(0,0,0):one}
    def power(i,j,k):
        if (i,j,k) not in cache:
            if not i+j:
                return {}
            prev=(i-1,j) if i else (0,j-1)
            arg=z if i else w
            cache[i,j,k]=join(*(mul(arg[d],power(*prev,k-d)) for d in range(k+1)))
        return cache[i,j,k]
    return join(*(mul({(0,0,k):v},power(i,j,n)) for (i,j,k),v in p.items()))

def degree(p):
    return max((m[2] for m in p),default=-1)

A={(i,j,i+j):F(x*y) for (i,x),(j,y) in product(enumerate([1,2,1]),repeat=2)}
r=F(2,7)
# Time variable is i*t. Use eta(0)=1 for the rotation check.
vort=[{(0,0,0):F(1)}]
z=[{(0,0,0):r}]
w=[z[0]]
uz,uw=[],[]
for j in range(4):
    psi=inverse(vort[j])
    uz.append(scale(2,mul(A,partial(psi,1))))
    uw.append(scale(-2,mul(A,partial(psi,0))))
    # Density equation. An advected constant scalar would give zero here.
    rhs=join(*(partial(mul(vort[j-k],velocity[k]),col)
               for k in range(j+1) for col,velocity in enumerate([uz,uw])))
    vort.append(scale(F(-1,j+1),rhs))
    if j==0:
        assert vort[1]
    def nextco(vel):
        return scale(F(1,j+1),join(*(compose(vel[k],z,w,j-k) for k in range(j+1))))
    next_z,next_w=nextco(uz),nextco(uw)
    z.append(next_z)
    w.append(next_w)
    n=j+1
    assert next_z[0,0,0]==r/F(2**n*factorial(n))
    assert next_w==scale((-1)**n,next_z)
    assert max(degree(vort[n]),degree(next_z))<=4*n
    print("order",n,"degrees (density, path)",degree(vort[n]),degree(next_z),
          "rotation coefficient",next_z[0,0,0])
