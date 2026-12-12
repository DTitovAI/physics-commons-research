"""Finite checks for the local bounds, independent of PDE formalization. Stdlib."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from random import Random
from math import sqrt

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def prodT(a,b):return [[dot(x,y) for y in b] for x in a]
def tr(a):return sum(a[i][i] for i in range(3))
def det(a):
    x,y,z=a
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-y[(i+2)%3]*z[(i+1)%3]) for i in range(3))
def contract(a,b):return sum(dot(x,y) for x,y in zip(a,b))
def add(a,b):return [[x+y for x,y in zip(u,v)] for u,v in zip(a,b)]
def eigen_grid():
    triples=cases=0
    for z,y,x in combinations_with_replacement(range(17),3):
        a,b,c=x*x,y*y,z*z
        psi=(a-b)*min(x,y+z)+(b-c)*z
        best=-1
        for e,f in product(range(-y,y+1),range(-z,z+1)):
            d=-e-f
            if abs(d)>x:continue
            cases+=1
            best=max(best,abs(a*d+b*e+c*f))
        assert best==psi==min(sum(w*abs(w*w-k) for w in (x,y,z)) for k in (a,b,c))
        assert 81*psi**2<=16*(a+b+c)**3
        discrepancy=(a+b+c)*(a**3+b**3+c**3)-(a*a+b*b+c*c)**2
        assert discrepancy==a*b*(a-b)**2+b*c*(b-c)**2+c*a*(c-a)**2
        assert (psi==0)==(discrepancy==0)
        triples+=1
    print("Spectral triples:",triples,"feasible traceless diagonals:",cases)
    # Non-rational x=sqrt(7), but the minimizing cap here equals 2.
    assert 7>2**2 and (7-1)*2==Q(4,9)*3**3
    assert 6*2*(-1)*(-1)==(7-1)*2

def matrices():
    # Isolate the algebraic gamma in a rational bracket by bisection.
    lo,hi=Q(2),Q(3)
    for _ in range(90):
        g=(lo+hi)/2
        if g**3<16:lo=g
        else:hi=g
    assert lo**3<16<hi**3
    K2lo=16/(27*(hi+2))
    rng=Random(571459)
    def vec():return [rng.randrange(-7,8) for i in range(3)]
    for _ in range(6000):
        B=[vec() for j in range(3)]
        B[2][2]=-B[0][0]-B[1][1]
        Z=[vec() for j in range(3)]
        C=add(prodT(B,B),prodT(Z,Z))
        a=contract(C,B)
        assert 81*a*a<=16*tr(C)**3
        assert max((a-(v-1)*det(B))**2 for v in (lo,hi))<=K2lo*tr(C)**3
        # Exact strain/rotation identities in general coordinates.
        H=[[B[i][j]+B[j][i] for j in range(3)] for i in range(3)]
        w=[B[2][1]-B[1][2],B[0][2]-B[2][0],B[1][0]-B[0][1]]
        whw=dot(w,[dot(row,w) for row in H])
        assert 8*det(B)==det(H)+whw
        assert 8*contract(prodT(B,B),B)==3*det(H)-whw
    print("Full rational matrix checks:",6000)
    g=float(lo)
    a,s=2/sqrt(3*(g+2)),sqrt(g/(3*(g+2)))
    K=4/(3*sqrt(3*(g+2)))
    c1=a-(g+2)*a**3/4
    c2=g*s/2-(g+2)*s**3/2
    assert max(abs(c1-K),abs(c2-K))<1.e-14
    assert a**3/4>0>-s*(1-s**2)/2
    print("Two branch maxima (rounded): %.12f %.12f"%(c1,c2))
    print("Reduction compared with 4/9 in the defect bound: %.6f%%"%(100*(1-9*K/4)))

def gaussian():
    # The independent three-atom quadrature matches all Gaussian moments through degree 5.
    # Here coordinates X=sqrt(3)*k. Check the covariance of the centered quadratics
    # and the unnormalized linear columns exactly, with no square roots.
    mass={-1:Q(1,6),0:Q(2,3),1:Q(1,6)}
    Qcov=[[0]*7 for _ in range(7)]
    for k in product(mass,repeat=3):
        p=mass[k[0]]*mass[k[1]]*mass[k[2]]
        v=[1,*k,*(3*i*i-1 for i in k)]
        for i,j in product(range(7),repeat=2):Qcov[i][j]+=p*v[i]*v[j]
    assert all(Qcov[i][j]==([1,Q(1,3),Q(1,3),Q(1,3),2,2,2][i] if i==j else 0)
               for i,j in product(range(7),repeat=2))
    print("Gaussian realization basis: all 49 Gram entries correct")
if __name__=="__main__":
    eigen_grid()
    matrices()
    gaussian()
    print("PASS. These checks do not test a general Euler solution.")
