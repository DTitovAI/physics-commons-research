"""Exact finite checks of the spectral and valuation computations."""
from itertools import permutations
from fractions import Fraction as Q

def matrix(d):
    m=d-1
    return [[m,2,1,0],[d*m*m,(2*d+1)*m,d*m,1],
            [0,-2*d,-1,0],[-2*d*m*m,-4*d*m,-2*d*m,-1]]

def det_at(B,z):
    total=0
    for p in permutations(range(4)):
        r=1
        for i,j in enumerate(p):
            r*=z*(i==j)-B[i][j]
            if sum(k>j for k in p[:i])%2:
                r=-r
        total+=r
    return total

def matrix_test(d):
    B=matrix(d)
    m=d-1
    a,b=2*d*d-d-3,2*d*d-4*d+3
    assert a>3*m
    for z in (-2,-1,0,2,5):
        assert det_at(B,z)==(z-m)*(z**3-a*z*z+b*z-m)
    # Independent full action in the basis of W1 (38).
    v=[2,3]+list(range(2*d))+list(range(2*d*m))
    def grouped(v):
        return v[:2]+[sum(v[2:2+2*d]),sum(v[2+2*d:])]
    for _ in range(4):
        x,y=v[:2]
        inf,iso=v[2:2+2*d],v[2+2*d:]
        w=[m*x+2*y+sum(inf),d*m*m*x+(2*d+1)*m*y+d*m*sum(inf)+sum(iso)]
        w.extend(-y-z for z in inf)
        w.extend(-m*x-2*y-sum(inf)-z for z in iso)
        assert grouped(w)==[sum(a*b for a,b in zip(row,grouped(v))) for row in B]
        v=w

def valuation_test(d):
    m=d-1
    for j in range(1,17):
        s=Q(1,m**j)
        assert d*s<d*m*s and d*s<2+m*s
        if j%2==0:
            assert d*m*s<2+(d-2)*s and d*m*s<2+m*s
        elif j>1:
            assert m*s<1 and d*m*s<2*d+2*s

def wild_test():
    # d=4 in characteristic 3, t=1, c=1,-1. On the first
    # y residual fiber, y^3 + eta*y - 2 = 0. Check gcd with
    # its derivative after division by the incoming root.
    for eta in (0,1):
        coeff=[-2%3,eta,0,1]
        derivative=[i*coeff[i]%3 for i in range(1,len(coeff))]
        assert derivative==[eta,0,0]
        if not eta:
            assert sum(c*2**i for i,c in enumerate(coeff))%3==0
        else:
            assert coeff[0]!=0 and derivative[0]==1

if __name__=="__main__":
    for d in range(3,65):
        matrix_test(d)
        valuation_test(d)
    wild_test()
    print("d=3..64: full action and quotient agree, quartic verified at five arguments")
    print("16 successive valuations per degree passed")
    print("d=4, characteristic 3: repeated fiber without perturbation, separable with it")
