"""Independent elementary checks for the escape triangles. No dynamical oracle."""
from math import asinh, acosh, cos, sin, tanh, sinh, pi, isclose
from fractions import Fraction as F
from itertools import combinations_with_replacement

def perimeter_bound(r):
    return 6*asinh(3**.5*sinh(r)/2)

# Poincare disk formula, independent of the chord-angle calculation
def z(r,k):
    return tanh(r/2)*complex(cos(k*pi/6),sin(k*pi/6))
def dist(a,b):
    return 2*asinh(abs(a-b)/((1-abs(a)**2)*(1-abs(b)**2))**.5)
def lengths():
    count=0
    for r in (.001, .25, 1., acosh(3), 3., 6.):
        pts=[0j]+[z(h*r,k) for k in range(12) for h in (.25,.8,1.)]
        mat=[[dist(a,b) for b in pts] for a in pts]
        m=0.
        for a,b,c in combinations_with_replacement(range(len(pts)),3):
            m=max(m,mat[a][b]+mat[b][c]+mat[c][a])
            count+=1
        assert isclose(m,perimeter_bound(r),rel_tol=1e-11)
        assert 4*r<m<6*r
    print("triangles checked, including repetitions",count)
    print("genus 2 upper bound %.8f versus %.8f"%(perimeter_bound(acosh(3)),6*acosh(3)))

def top():
    cases=0
    for i in range(31):
        for j in range(31-i):
            w=[F(k,30) for k in (i,j,30-i-j)]
            for d in [F(1), F(7,5), F(10), F(700)]:
                # units of delta. Test the worst permitted boundary-point distance d+2.
                s=[min(3*u,1)*(d-1) for u in w]
                assert min(s)>=0 and max(s)==d-1
                assert min(d+2-a for a in s)<=3
                cases+=1
    # Replacing three by two fails at the barycenter.
    assert F(10)-F(2,3)*(10-1)>3
    # Negative action on the top for a genus-two scale once in the inverse-square collar.
    P=perimeter_bound(acosh(3))
    for e in [1.e-6, 1.e-7, 1.e-8]:
        assert P**2/2 - e/(16*e**2*(1+P))<0
    print("barycentric and radius checks",cases,"and one negative control")

if __name__=='__main__':
    lengths()
    top()
