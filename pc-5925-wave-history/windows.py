"""Auxiliary tests for history.md. No stored personal or observational data."""
from fractions import Fraction as Q
from math import comb, tanh,cos,pi,prod,log,exp
import cmath
if not __debug__:
    raise SystemExit("Enable assertions")

def rank(vectors):
    basis={}
    for v in vectors:
        v=list(map(Q,v))
        for i,u in sorted(basis.items()):
            s=v[i]
            v=[x-s*y for x,y in zip(v,u)]
        if any(v):
            i=next(j for j,x in enumerate(v) if x)
            basis[i]=[x/v[i] for x in v]
    return len(basis)

# Test the rank-selection algorithm on polynomial maps with distinct
# tangent directions. The proof for the actual flow is analytic.
def jets(m,r):
    labels=[(i,j) for i in range(r+1) for j in range(r+1-i)]
    rows=[[int(k==(0,0)) for k in labels]]
    for slope in range(1,m+1):
        polynomial={(1,0):1,(0,1):slope,(2,0):slope**3,(0,2):slope+1,(1,1):1}
        h={(0,0):1}
        for _ in range(r):
            new={}
            for (i,j),x in h.items():
                for (a,b),y in polynomial.items():
                    k=(i+a,j+b)
                    if sum(k)<=r:new[k]=new.get(k,0)+x*y
            rows.append([new.get(k,0) for k in labels])
            h=new
    # Extra transverse direction dy.
    return rows, [int(k==(0,r)) for k in labels]

for m in range(1,7):
    prev=m*(m+1)//2
    end=m+(m-1)*(m-2)//2
    for r in range(m,end+1):
        rows,extra=jets(m,r)
        d=rank(rows)
        assert d-prev>=m
        if d==prev+m:
            assert rank(rows+[extra])==d+1
            print("maps, selected order, rank, rank with extra jet:",m,r,d,d+1)
            break
        prev=d
    else:raise AssertionError

# Non-polynomial scalar signal with unit sup norm in the unit disk.
# Check the interpolated value and derivative against the contour bounds.
def signal(x):
    return (0.2+0.25*x)/(1-0.42*x)
def evaluate(m):
    a,c,d=.55,.15,.12
    q=(a+d)/(1+a*d)
    w=(a-c)/2
    x=[-(a+c)/2+w*cos(pi*(j+.5)/m) for j in range(m)]
    total,deriv=0.,0.
    for j,z in enumerate(x):
        others=x[:j]+x[j+1:]
        coefficient=(1-z*z)*prod(-v*(1-v*z)/(z-v) for v in others)
        total+=coefficient*signal(z)
        deriv+=coefficient*(z+sum(v-1/v for v in others))*signal(z)
    err=abs(total-signal(0))
    diff=abs(deriv-(.25+.2*.42))
    print("nodes, value error, derivative error:",m,f"{err:.5g}",f"{diff:.5g}")
    assert max(err,d*diff) <= q**m/(1-d)
for m in (2,4,6,8,10):evaluate(m)
print("Auxiliary finite tests passed.")
