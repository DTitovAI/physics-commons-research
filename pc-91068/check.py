"""Exact rational certificate. Run python3 check.py (no packages required)."""
from fractions import Fraction as Q
from math import comb, lcm
from functools import reduce

# Integer coefficients, used as printed. Final four are P7, W94+, W98-, W98+.
C = {
 17: [144549,-837323,7493,-2283810,100656,0,4328699,0,-293703,2337618,
      961918,4013776,720740,0,0,0,0],
 18: [163371,-844152,-1478634,-2408154,-1362703,-1331688,4992656,4994031,
      -174287,2416606,-1291346,7286514,5478679,-13197,-3426,-24390,-23022]
}

def jac(d,b,t):
    u,v=(1+t)/2,(t-1)/2
    return sum(comb(d,j)*comb(d+b,j)*v**j*u**(d-j) for j in range(d+1))

def basis(t,x,y):
    a,b=(1+t)**2/4,(1-t)**2/4
    z=2*a*b*x*y
    h,j=2*x*x-1,2*y*y-1
    r,s=a*a*h,b*b*j
    # d^9_{m,-m}(t) = (-1)^(9-m) d^9_{m,m}(-t).
    w4=r*jac(5,8,t)-s*jac(5,8,-t)
    u=a**4*(2*h*h-1)*jac(1,16,t)
    v=-b**4*(2*j*j-1)*jac(1,16,-t)
    return [1,t,t**2,t**3,t**4,z,t*(a*a+b*b+z),t*t*(a*a+b*b+z),
            r,s,t*r,t*s,t*t*(r+s+z),jac(7,0,t),w4,u-v,u+v]

def dot(c,y):
    assert len(c)==len(y)
    return sum(a*b for a,b in zip(c,y))

def values(n,swap,t,w):
    a,b=(21*t-4)*(1+t)**2/4,(21*t+14)*(1-t)**2/4
    if swap: a,b=b,a
    z=n-17-b*w
    x,y=(z/a,w) if a else (Q(0),w)
    if swap: x,y=y,x
    assert a
    return dot(C[n],basis(t,x,y))*a**4,a*a-b*b,a*a-z*z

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
    for n,c in C.items():
        assert max(c[13:])<=0
        mean=[1,0,Q(1,3),0,Q(1,5),0,0,Q(22,105)]+[0]*9
        sep=dot(c,basis(Q(1),Q(1),Q(1)))-n*dot(c,mean)
        assert sep>0
        print(n,'diagonal excess',sep)
        for sw in [False,True]:
            print('eliminate','y' if sw else 'x','leaves, depth',verify(tuple(coeff(n,sw))))
