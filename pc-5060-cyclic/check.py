"""Local tests for cyclic Newtonian configurations. Python 3, standard library."""
from fractions import Fraction as F
from math import isqrt, sin, cos, pi
from itertools import product, combinations

def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))

def scale(c, x):
    return tuple(c*a for a in x)

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def det(x, y):
    return x[0]*y[1]-x[1]*y[0]

def J(x):
    return (-x[1], x[0])

def sq(x):
    return dot(x,x)

def mv(A,v):
    return [dot(row,v) for row in A]

def transpose(A):
    return list(zip(*A))

def center(q,m):
    return tuple(dot(t,m)/sum(m) for t in transpose(q))

def ratlength(x):
    v=F(sq(x))
    a=F(isqrt(v.numerator),isqrt(v.denominator))
    assert a*a==v and a>0
    return a

def stress(q,m,p,K):
    n=len(q)
    S=[[F(0)]*n for _ in q]
    for i,j in combinations(range(n),2):
        r=ratlength(sub(q[i],q[j]))
        w=m[i]*m[j]*(r**(-p)-K)
        S[i][i]+=w
        S[j][j]+=w
        S[i][j]=S[j][i]=-w
    return S

def support(normals):
    n=len(normals)
    H=[[F(0)]*n for _ in normals]
    for i,u in enumerate(normals):
        j=(i+1)%n
        v=normals[j]
        assert det(u,v)>0
        f=F(1)/det(u,v)
        H[i][j]=H[j][i]=f
        H[i][i]-=f*dot(u,v)/sq(u)
        H[j][j]-=f*dot(u,v)/sq(v)
    assert min(mv(H,[1]*n))>0
    assert all(not any(mv(H,x)) for x in transpose(normals))
    return H

def contact(q,m,H):
    # Shift a height until one or more inequalities bind. Independently
    # reconstruct the support point and verify all the support inequalities.
    n=len(q)
    a=[sub(x,center(q,m)) for x in q]
    u=mv(H,[1]*n)
    count=0
    for h0 in product((-1,0,1), repeat=n):
        c=min(t/v for t,v in zip(mv(H,h0),u))
        h=[v-c for v in h0]
        l=mv(H,h)
        if not any(l):
            continue
        assert min(l)==0
        for i in range(n):
            if l[i]:
                continue
            j=(i+1)%n
            v=scale(1/det(a[i],a[j]),sub(scale(h[j],J(a[i])),scale(h[i],J(a[j]))))
            z=[x-dot(b,v) for x,b in zip(h,a)]
            assert min(z)==0 and max(z)>0 and z[i-1]==z[i]==z[j]==0
            count+=1
    return count

def kite(p):
    a,b=F(7,25),F(24,25)
    q=[(F(1),F(0)),(a,b),(F(-1),F(0)),(a,-b)]
    A,B,C,D=[F(r)**(-p) for r in (F(6,5),F(8,5),2,2*b)]
    K=(A*B-C*D)/(A+B-C-D)
    c=K-D
    m=[c*(1+a)/(A-K),F(1),c*(1-a)/(B-K),F(1)]
    assert min(m)>0 and sq(center(q,m))>0 and c>0
    S=stress(q,m,p,K)
    g=[1+a,-1,1-a,-1]
    assert S==[[c*x*y for x in g] for y in g]
    assert all(not any(mv(S,x)) for x in [[1]*4]+transpose(q))
    u=[sub(x,center(q,m)) for x in q]
    H=support(u)
    # Compare two formulas for the mixed angular/scale variation.
    total=miss=0
    for s,t0,t1,t2 in product(range(-2,3),repeat=4):
        t=[t0,t1,t2,0]
        v=[sub(scale(s,x),scale(-y,J(x))) for x,y in zip(q,t)]
        left=right=0
        for i,j in combinations(range(4),2):
            dx=sub(q[i],q[j])
            dv=sub(v[i],v[j])
            r=ratlength(dx)
            e=dot(dx,dv)/r**2
            Aij=m[i]*m[j]*r**(2-p)
            Bij=m[i]*m[j]*K*r**2
            left+=p*Aij*e**2-(Aij-Bij)*sq(dv)/r**2
            right+=((p-2)*Aij+2*Bij)*e**2
        st=dot(t,mv(S,t))
        assert left==right+st and (left>0)==bool(s or any(t))
        total+=1
        miss+=(left!=right)
    assert miss>0
    print("kite p=%d  off-center=yes  rank=1  Hessians=%d  fail without stress=%d  contacts=%d"%
          (p,total,miss,contact(q,m,H)))

def diameter_case():
    q=[(1,0),(0,1),(-1,0),(0,-1)]
    H=support(q)
    h=[1,0,1,0]
    assert mv(H,h)==[0,2,0,2]
    assert H[0][0]==H[2][2]==0
    print("square  segment support  length vector 0 2 0 2  endpoint block singular=yes")

def longer_runs():
    # A rational octagon of deliberately uneven angular spacings.
    u,v=F(3,5),F(4,5)
    q=[(1,0),(v,u),(0,1),(-u,v),(-1,0),(-v,-u),(0,-1),(u,-v)]
    H=support(q)
    h=[abs(y) for x,y in q]
    assert [j for j,a in enumerate(mv(H,h)) if a]==[0,4]
    for end in (3,4):
        z=[(q[i][1] if 0<i<end else 0) for i in range(8)]
        y=mv(H,z)
        assert all(z[i]>0 and y[i]<=0 for i in range(1,end))
        assert (y[end-1]==0)==(end==4)
    print("rational octagon  short run and exact semicircle passed")

def regular(n):
    q=[(cos(2*pi*i/n),sin(2*pi*i/n)) for i in range(n)]
    r=[sq(sub(q[0],x))**0.5 for x in q[1:]]
    K=sum(1/y for y in r)/sum(y*y for y in r)
    lam=[sum((x**-3-K)*(1-cos(2*pi*j*k/n)) for j,x in enumerate(r,1)) for k in range(n)]
    assert max(abs(lam[k]) for k in (0,1,n-1))<1e-8
    assert min(lam[2:-1])>0
    if n==8:
        # Radial alternation is transverse to the manifold of cyclic points.
        v=[scale((-1)**i,x) for i,x in enumerate(q)]
        B=0.
        for j,x in enumerate(r,1):
            w=sub(v[0],v[j])
            B+=3*dot(sub(q[0],q[j]),w)**2/x**5 - (x**-3-K)*sq(w)
        assert B<0
        print("regular octagon  unrestricted radial alternation  quadratic form %.6f"%(B*n/2))

if __name__=='__main__':
    assert __debug__
    for p in (2,3,4,7):
        kite(p)
    diameter_case()
    longer_runs()
    for n in range(4,65):
        regular(n)
    print("regular polygons 4..64  floating-point spectral sanity checks passed")
