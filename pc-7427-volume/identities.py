"""Finite algebra and witness tests. These do not prove the infinite-volume results."""
from fractions import Fraction as Q
from math import factorial as fac
from itertools import product

if not __debug__:
    raise RuntimeError("Use Python without -O")

# Integrate even monomials over c+w >= 0, using central symmetry.
def moment(i,j):
    def power(k):
        return Q(2,k+1) if k%2==0 else Q(0)
    def monomial(l,m):
        return (power(l)-(-1)**(m+1)*power(l+m+1))/(m+1)
    return (2*monomial(i,j)-monomial(i+1,j)-monomial(i,j+1))/4
assert [moment(0,0),moment(2,2),moment(4,0)]==[Q(2,3),Q(4,63),Q(4,35)]
assert 2*(2*moment(2,2)-moment(4,0))==Q(8,315)
print('integrals',moment(0,0),moment(2,2),moment(4,0),'kinetic saving',Q(8,315))
# Count ordered pairs of unbarred modes at fixed c and output w,
# and compare to a direct triple enumeration with signed kinetic multiplier.
for b in (3,9,31,81):
    r=range(-(b//2),b//2+1)
    count=correct=0
    for i,j,k in product(r,repeat=3):
        l=i+j-k
        if l in r:
            count+=1
            correct+=l*l*(2*(i*i+j*j-k*k)-l*l)
    assert correct==sum((b-abs(k+l))*l*l*(2*k*k-l*l) for k,l in product(r,repeat=2))
    assert count==sum(b-abs(k+l) for k,l in product(r,repeat=2))
    assert count*3==b*(2*b*b+1)
    print('band modes',b,'mass saving',Q(2*count,b**3),'kinetic saving',Q(32*correct,b**7))
for j in range(18):
    direct=[fac(j),fac(j+1),fac(j+1),Q(fac(j+2),2),fac(j+2)-2*fac(j+1)+fac(j),
            Q(fac(j+3)-4*fac(j+2)+4*fac(j+1),2)]
    assert max(direct)==direct[-1]==Q(fac(j+1)*(j*j+j+2),2)
print('six coordinate moments checked through order 17')
# Complex integer examples, only exactly representable integers of small magnitude.
def sq(z):
    return int((z.conjugate()*z).real)
grid=(0j,1+2j,-1j,3-1j,-2-2j,-3+1j,2j)
for xi,w,A,R in product(grid,repeat=4):
    u=xi+w
    s=sq(xi)
    delta=sq(u)-s
    B=2*s*sq(w)+delta**2
    assert B==sq(u)**2-s*s-4*s*(xi.conjugate()*w).real
    assert sq(w)**2<=3*B
    assert sq(w)**2<=2*B+8*s*sq(w)
    true=-(sq(u)-2)*(A.conjugate()*u).imag+(R.conjugate()*w).imag
    L=-1j*((2*s-2)*A-xi**2*A.conjugate()-R)
    linear=(L.conjugate()*w).real
    assert true==linear-(s-2+sq(w))*(A.conjugate()*xi).imag-delta*(A.conjugate()*w).imag
    # Sign of the terms in the W form, including transfer of K to the reference.
    KU=R+2j*A
    KW=KU-A
    lhs=(sq(u)*u.conjugate()*KU+KW.conjugate()*((sq(u)-2)*u)).imag
    assert lhs+2*(KU.conjugate()*u).imag==-(sq(u)-2)*(A.conjugate()*u).imag
print('complex expansions and signs checked on',len(grid)**4,'tuples')
# Majorant at q0=0.24 for the derivative in the deterministic argument.
q0=Q(6,25)
zbound=4*q0*(1+q0)/(1-q0)**3+4*q0/(1-q0)**2+1/(1-q0)
assert zbound<10
print('second derivative majorant',zbound)
for p,v,a,gain,j,d,centibits in [
 (64,1000,0,963965,1756612,2670909,458),
 (36,10000,0,993252,188539,286890,697),
 (50,1000,1,952457,1944493,2838852,409),
 (25,10000,1,990074,200278,298613,633)]:
    p,v,a,gain,j,d=Q(p,1000),Q(1,v),Q(a,20),Q(gain,10**6),Q(j,10**9),Q(d,10**9)
    H=(p+v)**2+(p+v)/3
    estimate=gain*j+(1-gain)*(p-gain*(p+v))+gain*gain*v
    estimate+=2*a*(1-gain)*max(0,gain*H-97*p/300)
    assert estimate<d+Q(1,10**9)
    eta=sum((-2*a/3)**k/fac(k) for k in range(6))
    assert (p*eta/max(d,estimate))**100>2**centibits
    print('rounded row',p,'passes',centibits,'/100')
