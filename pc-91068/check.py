"""Exact rational certificate. Run python3 check.py (no packages required)."""
from fractions import Fraction as Q
from math import comb, lcm
from functools import reduce

# Replacement supplied by the maintainer in #11012, comment 8213203681.
W = (1978,3118,-5251,-10000,10000,1389,7843,8171,-709,-1427,-10000,-10000)
P = ((5,4,-1,2182),(7,0,1,359),(7,4,1,284),(8,4,1,145),
     (8,4,-1,163),(9,4,1,111),(9,8,1,39),(9,8,-1,51))
MU = (0,Q(1,3),0,Q(1,5),0,0,Q(22,105),0,0,0,0,0)

def jac(d,b,t):
    u,v=(1+t)/2,(t-1)/2
    return sum(comb(d,j)*comb(d+b,j)*v**j*u**(d-j) for j in range(d+1))

def basis(t,x,y):
    a,b=(1+t)**2/4,(1-t)**2/4
    z=2*a*b*x*y
    h,j=2*x*x-1,2*y*y-1
    r,s=a*a*h,b*b*j
    L=a*a+b*b+z
    return [t,t*t,t**3,t**4,z,t*L,t*t*L,r,s,t*r-t**5/16,t*s-t**5/16,t*t*(r+s+z)]

def rot(l,m,e,t,x,y):
    def term(t,x):
        a=((1+t)/2)**m * jac(l-m,2*m,t)
        z=2*x*x-1
        return a*(z if m==4 else 2*z*z-1)
    if m==0:return jac(l,0,t)
    return term(t,x)+e*(-1)**(l-m)*term(-t,y)

def positive(t,x,y):
    v=basis(t,x,y)
    diag=basis(Q(1),Q(1),Q(1))
    f=dot(W,[r+(d-17*mu)/16 for r,d,mu in zip(v,diag,MU)])
    f+=sum(p*(rot(l,m,e,t,x,y)+Q(1,16)) for l,m,e,p in P)
    return -f

def dot(c,y):
    assert len(c)==len(y)
    return sum(a*b for a,b in zip(c,y))

def values(n,swap,t,w):
    a,b=(21*t-4)*(1+t)**2/4,(21*t+14)*(1-t)**2/4
    if swap: a,b=b,a
    assert n==17
    z=-b*w
    x,y=(z/a,w) if a else (Q(0),w)
    if swap: x,y=y,x
    assert a
    return positive(t,x,y)*a**4,a*a-b*b,a*a-z*z

def transform(m):
    # L_j(u) = product_{k!=j} ((m+1)*u-k-1/2)/(j-k), in Bernstein basis.
    cols=[]
    for j in range(m+1):
        v=[Q(1)]
        for k in range(m+1):
            if k==j: continue
            # Unnormalized basis u^i (1-u)^(d-i)
            v=[Q((2*m-2*k+1)*p-(2*k+1)*q,2*(j-k)) for p,q in zip([0]+v,v+[0])]
        cols.append([p/comb(m,i) for i,p in enumerate(v)])
    return list(zip(*cols))

def transpose(t):
    return list(zip(*t))

def coeff(n,swap):
    dt,du=21,4
    L,R=transform(dt),transform(du)
    grid=[[values(n,swap,Q(2*i-dt,dt+1),Q(2*j-du,du+1)) for j in range(du+1)]
          for i in range(dt+1)]
    for f in range(3):
        tmp=[[dot(row,col) for row in R] for col in
             [[p[f] for p in r] for r in grid]]
        mat=[[dot(row,col) for col in transpose(tmp)] for row in L]
        den=reduce(lcm,(q.denominator for row in mat for q in row))
        yield [[int(q*den) for q in row] for row in mat]

def bisect(v):
    l=[];r=[]
    while v:
        l.append(v[0]<<(len(v)-1))
        r.append(v[-1]<<(len(v)-1))
        v=[x+y for x,y in zip(v,v[1:])]
    return l,r[::-1]

def split(m,axis):
    if axis: m=transpose(m)
    for a in zip(*(bisect(r) for r in m)):
        yield transpose(a) if axis else list(a)

def verify(rect,d=0):
    p,g,h=rect
    if min(map(min,p))>0 or max(map(max,g))<0 or max(map(max,h))<0:
        return 1,d
    assert d<68, 'uncertified rectangle'
    a,b=zip(*(split(m,d%2==0) for m in rect))
    l,u=verify(a,d+1)
    r,v=verify(b,d+1)
    return l+r,max(u,v)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('This verifier needs assertions enabled.')
    assert all(p>=0 and rot(l,m,e,Q(1),Q(1),Q(1))==1 for l,m,e,p in P)
    for sw in [False,True]:
        print(17,'eliminate','y' if sw else 'x','leaves, depth',verify(tuple(coeff(17,sw))))
