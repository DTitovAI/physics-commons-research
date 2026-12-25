"""Finite diagnostics for PC-14288. No external dependencies."""
import math
from itertools import product
from fractions import Fraction as F

def entropy_bound():
    # Compare the exact polynomial coefficient for every power up to 10
    # against the bound for all powers via ratios for all balanced two-color
    # counts and many three-color counts.
    total=0
    for b in range(3,44):
        for i in range(b//2+1):
            for j in range(b//2+1):
                k=b-1-i-j
                if not 0<=k<=b//2:
                    continue
                assert all(2*sum(t**l for t in (i,j,k))<=b**l for l in range(2,11))
                total+=1
    # Long chains violate the balanced-color inequality.
    assert 2*99**2>100**2
    print("balanced counts:",total,"including zero colors. One-color control rejected")

def right(m,c):
    a,b,u,v=m
    return ((a,b+2*a,u,v+2*u),(a,b-2*a,u,v-2*u),(a+2*b,b,u+2*v,v),
            (a-2*b,b,u-2*v,v))[c]

def norm(m):
    return sum(t*t for t in m)

def proj(m):
    return m if m[0]>0 else tuple(-t for t in m)

def tree(bound):
    todo=[((1,0,0,1),-1)]
    seen=set()
    colors=[0,0]
    while todo:
        m,old=todo.pop()
        assert proj(m) not in seen
        seen.add(proj(m))
        for k in range(4):
            if old>=0 and k==(old^1):
                continue
            new=right(m,k)
            assert norm(new)>norm(m)
            if norm(new)<=bound:
                colors[k//2]+=1
                todo.append((new,k))
    assert sum(colors)==len(seen)-1 and colors[0]==colors[1]
    return seen,colors

def columns(M):
    pairs=set()
    for a in range(1,M+1,2):
        for c in range(2,M+1,2):
            if math.gcd(a,c)!=1:
                continue
            d=pow(a,-1,2*c)
            b=(a*d-1)//c
            assert b%2==0 and d%2==1 and a*d-b*c==1
            m=(a,b,c,d)
            assert norm(m)<=10*M*M
            pairs.add(m)
    return pairs

def multiscale():
    # Strict factorial inequality tested in exact integers.
    for h,j in [(1,48),(2,1500)]:
        a=math.factorial(j)
        assert a*a>(256*h)**(h*j)
        loss=h*j*math.log(16*math.sqrt(h))
        L=2*j*math.log(16*math.sqrt(h))+j*(j+1)*math.log(2)
        eta=2*(math.lgamma(j+1)-loss)/L
        assert eta>0
        print("h, J, illustrative exponent gain:",h,j,round(eta,9))

def midpoint():
    # Lorentz midpoint computed from independent coordinates in the plane.
    for s in [0,0.5,1.5,3,5]:
        for t,angle in product([0,1,2,5],[0,.4,1.7,math.pi]):
            u=math.cosh(t)
            v=math.sinh(t)*math.cos(angle)
            cosh2=math.cosh(s)*u-math.sinh(s)*v
            coshm=math.cosh(s/2)*u-math.sinh(s/2)*v
            assert abs(coshm-(u+cosh2)/(2*math.cosh(s/2)))<1.e-10
    print("midpoint identity: 80 sample triples")

if __name__=='__main__':
    entropy_bound()
    for M in (4,12,30):
        seen,colors=tree(10*M*M)
        sample=columns(M)
        assert sample<=seen and len(sample)>0
        print("M, vertices, color counts, column witnesses:",M,len(seen),colors,len(sample))
    multiscale()
    midpoint()
