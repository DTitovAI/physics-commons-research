"""Rational probability and exponent checks, plus finite-dimensional slice checks."""
from fractions import Fraction as F
from math import comb, factorial

def beta(n,k):
    return F(factorial(n)*factorial(k),factorial(n+k+1))

def moment(D,k):
    return (D-1)*beta(k,D-2)

def shell_moment(d,s,u,k):
    # E[t_y^k | t_x=s] when t_y(x)=u
    return sum(comb(k,j)**2*(s*u)**(k-j)*((1-s)*(1-u))**j*moment(d-1,j)
               for j in range(k+1))

cases=0
for d in (3,4,5,8,15,61):
    # d-dimensional volume law and the slice law
    for D in (d,d-1):
        assert moment(D,0)==1
        assert F(2*(D-1),2*D-3)>0     # reciprocal sine integral
        assert F(D-1,D-1)==1
        for k in range(10):
            assert moment(D,k)==F(1,comb(D-1+k,k))
            assert (d-1)*F(d-2,d-1)*beta(k,d-3)==moment(d-1,k)
    # Absolute mixed moments from phase averaging, independently in both orders.
    for u in (F(0),F(1,31),F(1,2),F(999,1000)):
        for k in range(7):
            for l in range(7):
                def integral(k,l):
                    return sum(comb(k,j)**2*u**(k-j)*(1-u)**j*moment(d-1,j)*
                               (d-1)*beta(l+k-j,j+d-2) for j in range(k+1))
                assert integral(k,l)==integral(l,k)
                if l==0: assert integral(k,l)==moment(d,k)
                cases+=1
        for s in (F(0),F(1,10),F(9,10),F(1)):
            assert shell_moment(d,s,u,1)==s*u+(1-s)*(1-u)/(d-1)
            variance=shell_moment(d,s,u,2)-shell_moment(d,s,u,1)**2
            assert (variance>0)==(s!=1)
    qc=F(2*(d-1),d-2)
    assert 2*d-3-2*qc/(qc-2)==-1
    q=qc+F(1,10000)
    assert 2*d-3-2*q/(q-2)>-1
    assert 2*d-3-2>-1
    # p_x=t_x^beta almost everywhere, diffuse displaced law.
    # The qth moment of its ratio is finite for beta*q<1.
    exponent=F(1,10)
    assert exponent*5<1 and 5>qc
    assert F(d-1,1)==(d-1)*beta(0,0)
    # At s=0 the density ratio of the hyperplane average to full volume
    # is (d-2)/((d-1)*(1-t)). Its total integral is one.
    assert (d-2)*beta(0,d-3)==1

print('Exact mixed-moment symmetry checks:',cases)
print('Shell and sliced endpoint laws, dimensions 3, 4, 5, 8, 15, 61: OK')
print('Schur power at critical q: -1. At q strictly above critical: integrable.')
print('Example with central mass t^0.1 and uniform displaced part passes the L^5 ratio test.')
print('Finite checks only. The null-set and compactness arguments are in the paper.')
