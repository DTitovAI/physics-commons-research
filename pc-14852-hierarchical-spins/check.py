"""Finite rational cross-checks for the regression and width estimates. Python >=3.9."""
from fractions import Fraction as F
from itertools import product


def common(v,w):
    j=0
    for a,b in zip(v,w):
        if a!=b:
            break
        j+=1
    return j


def regression(b,m,root):
    leaves=list(product(range(b), repeat=m))
    # Coefficient vectors from the parent formula. Test orthogonality
    # against every terminal label using a separate covariance computation.
    matrix=[[root+common(x,y) for x in leaves] for y in leaves]
    path=leaves[-1]
    count=0
    for n in range(m):
        v=path[:n]
        s=sum(F(1,b**j) for j in range(1,m-n+1))
        avg=[F(int(x[:n]==v),b**(m-n)) for x in leaves]
        if n==0:
            coef=[a*root/(root+s) for a in avg]
        else:
            coef=[(a+s*c)/(1+s) for a,c in zip(avg,coef)]
        for y,row in zip(leaves,matrix):
            assert sum(a*c for a,c in zip(row,coef))==root+common(v,y)
            count+=1
        var=root+n-sum(c*(root+common(v,y)) for c,y in zip(coef,leaves))
        assert 0<=var<=s
    return count


def widths():
    count=0
    for r in range(51):
        for l in range(r+1):
            # The smallest admissible right length has endpoint sqrt(2r^2-l^2).
            # Verify r-l <= (1+sqrt(2)) * (sqrt(2r^2-l^2)-r).
            a=2*r*r-l*l
            # Use r+(sqrt(2)-1)(r-l) = l+sqrt(2)(r-l).
            h=a-l*l-2*(r-l)**2
            assert h>=0 and h*h>=8*l*l*(r-l)**2
            for j in range(1,10):
                u=r+1+l
                z=F(j,10)
                assert r*r+z*z*(u*u-r*r) <= (r+z*(u-r))**2
                count+=1
    return count


def flow():
    # d/ds log Vandermonde, comparing root-motion and pair formulas.
    count=0
    for roots in [(-7,-4,-1),(-100,-98,-2,-1),(-11,-7,-6,-3,-2)]:
        for n in range(2,11):
            S=[sum(F(1,x-y) for y in roots if x!=y) for x in roots]
            dz=[-F(n,2)-2*x*c for x,c in zip(roots,S)]
            direct=sum((dz[i]-dz[j])/(x-y) for i,x in enumerate(roots)
                       for j,y in enumerate(roots) if i<j)
            assert direct==-2*sum(x*c*c for x,c in zip(roots,S))>0
            count+=1
    return count


if __name__=="__main__":
    assert __debug__
    print("posterior covariance identities",sum(regression(b,m,a)
          for b,m in [(2,4),(4,3),(9,2)] for a in [0,1,F(3,7)]))
    print("width comparisons",widths())
    print("root flow identities",flow())
