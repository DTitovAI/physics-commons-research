"""Independent finite checks of the billiard Jacobian and channel examples."""
from fractions import Fraction as Q
from math import cos,sin,pi,prod

# Cross-check elimination with the determinant continuant in rational arithmetic.
a=Q(1,160)
for n in range(1,26):
    ell=[Q(10+i%7,9) for i in range(n)]
    c=[Q(6+i%5,10) for i in range(n+1)]
    v,u=Q(0),Q(1)
    w=c[0]*c[n]/ell[-1]
    D=None
    for j in range(1,n):
        diag=2*c[j]/a+c[j]**2*(1/ell[j-1]+1/ell[j])
        v,u=u,diag*u-(c[j-1]*c[j]/ell[j-1])**2*v
        D=diag/c[j]-(c[j]*c[j-1]/(ell[j-1]**2*D) if j>1 else 0)
        assert D>=2/a
        w*=c[j]/(ell[j-1]*D)
    assert w==prod(c[i]*c[i+1]/ell[i] for i in range(n))/u
print("exact Jacobian identities for 1 through 25 flights")

a=.006
centers=[0j,1+0j,.5+.875j,3.2+.41j,4.2+.41j,3.7+1.285j]
def unit(z):return z/abs(z)
def vec(x):return complex(cos(x),sin(x))
def dot(x,y):return (x.conjugate()*y).real
def flight(path,s,t):
    m=len(path)-1
    C=[centers[i] for i in path]
    q=C[:]
    q[0]+=a*vec(s)
    q[-1]+=a*vec(t)
    for _ in range(20):
        v=[unit(y-x) for x,y in zip(q,q[1:])]
        q[1:-1]=[C[i]+a*unit(v[i]-v[i-1]) for i in range(1,m)]
    v=[unit(y-x) for x,y in zip(q,q[1:])]
    normals=[unit(x-y) for x,y in zip(q,C)]
    c=[dot(x,y) for x,y in zip(normals,v)]+[dot(normals[-1],-v[-1])]
    for i in range(1,m):
        assert abs(c[i]+dot(normals[i],v[i-1]))<2e-12
    ell=[abs(y-x) for x,y in zip(q,q[1:])]
    w=max(0,c[0])*max(0,c[-1])/ell[-1]
    D=None
    for j in range(1,m):
        D=2/a+c[j]*(1/ell[j-1]+1/ell[j])-(c[j]*c[j-1]/(ell[j-1]**2*D) if j>1 else 0)
        w*=c[j]/(ell[j-1]*D)
    return dot(1j*vec(s),v[0]),w

# Central differences of the actual starting tangential velocity.
for path in ([0,1],[0,1,2],[0,1,2,0],[0,1,0,1],[1,0,3,4]):
    from cmath import phase
    s=phase(centers[path[1]]-centers[path[0]])+.17
    t=phase(centers[path[-2]]-centers[path[-1]])-.12
    h=.0003
    w=flight(path,s,t)[1]
    observed=abs(flight(path,s,t+h)[0]-flight(path,s,t-h)[0])/(2*h*a)
    assert w>0 and abs(observed/w-1)<.0008
    print("geometric path",list(path),"relative derivative error",format(abs(observed/w-1),".3g"))

# Compare weights, including invisibility, on two translated triangles.
points=[2*pi*(j+.37)/9 for j in range(9)]
for path in ([0,1,2],[2,1,0,2]):
    for s in points:
        for t in points:
            l=flight(path,s,t)[1]
            r=flight([i+3 for i in path],s,t)[1]
            assert abs(l-r)<1e-11*max(l,r,1e-10)
print("162 paired endpoint samples on translated copies agree")

# Unweighted counts only. Equal internal pressures in the proof follow
# from congruence, not from a uniform flight probability.
for bridge in (False,True):
    A=[1]*3+[0]*3
    for n in range(1,61):
        A=[sum(A[i] for i in range(6) if (i//3==j//3 and i!=j)
               or (bridge and i==0 and j==3)) for j in range(6)]
        assert sum(A[:3])==3*2**n
        assert sum(A[3:])==(n*2**(n-1) if bridge else 0)
for n in range(1,41):
    P=[1,0]
    for i in range(n):
        P=[2*P[1],2*P[0]]
    assert P[n%2]==2**n and P[1-n%2]==0
print("parallel, one-way and alternating path counts OK")

# Section 6, example 5. An edge deletion leaves a primitive graph.
# The test checks combinatorics and an illustrative two-rate model only.
from itertools import product
edges={(i,j) for i in range(3) for j in range(3) if i!=j}
small=edges-{(0,1)}
for graph in (edges,small):
    paths=graph.copy()
    for j in range(4):
        paths={(i,k) for i,m in paths for p,k in graph if m==p}
    assert paths==set(product(range(3),repeat=2))
assert small<edges
for n in (1,5,10,20):
    a,b=Q(1,2)**n,Q(1,3)**n
    assert b/(a+b)<Q(2,3)**n and b/b==1
print("both graph powers positive, one strict subshift, two-rate access check OK")
