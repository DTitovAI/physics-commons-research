"""Exact sanity checks. The proof, including the recovery argument, is analytic."""
from fractions import Fraction as F
from itertools import product


def metrics():
    count=0
    for T,eps in product([0,F(1,10),F(1,2),1,3],[0,F(1,17),1,11]):
        den=F(T*T+eps)
        if den==0:
            continue
        assert 1+eps>0 and den>0
        for x,v in product(map(F,range(-6,7)),repeat=2):
            gx=(-x-T*v)/den
            gv=(T*x-eps*v)/den
            assert -eps*gx+T*gv==x and -T*gx-gv==v
            assert eps*gx**2+gv**2==(x**2+eps*v**2)/den
            # Radial displacement derivative for the compressing field.
            assert x*(-eps*x+T*v)+v*(-T*x-v)==-eps*x*x-v*v
            count+=1
    return count


def coupling():
    # Marginal position matching versus phase-space matching.
    mu=[(-1,9),(1,-9)]
    nu=[(-1,-9),(1,9)]
    for e in [F(0),F(1,200),F(1,81),F(1,40),F(1)]:
        def cost(pairs):
            return sum((x-y)**2+e*(v-w)**2 for (x,v),(y,w) in pairs)/(2*(1+e))
        vals=[cost(zip(mu,order)) for order in [nu,nu[::-1]]]
        assert min(vals)==min(324*e,4)/(1+e)
        print("epsilon",e,"optimal squared transport",min(vals))


def covariance():
    # C'(0)=M+M^t, then C''(0)=M C'(0)+C'(0) M^t.
    for t in [F(1,3),1,5]:
        M=[[0,t],[-t,-1]]
        C=[[1,0],[0,1]]
        def step(C):
            return [[sum(M[i][k]*C[k][j]+C[i][k]*M[j][k]
                         for k in range(2)) for j in range(2)] for i in range(2)]
        A=step(C)
        assert A==[[0,0],[0,-2]]
        assert step(A)[0][0]==0 and step(step(A))[0][0]==-4*t*t


if __name__=="__main__":
    assert __debug__
    print("matrix and dissipation tests",metrics())
    coupling()
    covariance()
    print("Gaussian covariance checks passed")
