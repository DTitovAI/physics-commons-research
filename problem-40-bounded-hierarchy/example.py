"""Exact finite tests in the mean-flux relaxation, one to four modes.
Uses polynomials in height. Horizontal waves are normalized sqrt(2) cos(kx).
"""
from fractions import Fraction as Q


def add(*ps):
    return [sum(p[i] for p in ps if i<len(p)) for i in range(max(map(len,ps)))]


def scale(p,c):
    return [a*c for a in p]


def prod(p,q):
    a = [Q(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            a[i+j]+=x*y
    return a


def diff(p):
    return [k*x for k,x in enumerate(p) if k]


def integ(p):
    return sum(Q(x,j+1) for j,x in enumerate(p))


def n2(p):
    return integ(prod(p,p))


def example(m, power):
    y=[0,1]
    z=[0,1,-1]
    flux=[Q(0)]
    cost=scalar=0
    for i in range(m):
        k=8*3**i
        factor=add([1],scale(y,i))
        w=scale(prod(prod(z,z),factor),Q(power,5**i))
        eta=scale(prod(z,factor),Q(1,3**i))
        assert w[0]==sum(w)==diff(w)[0]==sum(diff(w))==0
        assert eta[0]==sum(eta)==0
        cost+=n2(diff(diff(w)))/k**2+2*n2(diff(w))+k**2*n2(w)
        scalar+=n2(diff(eta))+k**2*n2(eta)
        flux=add(flux,prod(w,eta))
        # Highest horizontal mode doubled. The Wronskian is not zero.
        residual=add(prod(w,diff(eta)),scale(prod(diff(w),eta),-1))
        assert n2(residual)>0
    p=integ(flux)
    var=n2(flux)-p**2
    c=p/(scalar+var)
    J=1+c*p
    dbar=add([-1-c*p],scale(flux,c))
    assert integ(dbar)==-1
    profile=add(scale(dbar,-1),scale(flux,c))
    assert profile[0]==J and not any(profile[1:])
    assert n2(dbar)+scalar*c*c==J
    assert J>1
    for t in [Q(1),Q(7,4),Q(5),Q(50),Q(1000)]:
        maxcost=max(min(Q((8*3**i)**2,1728)/t**4,t*t/(8*3**i)**4) for i in range(m))
        assert J<=t+cost*maxcost
    if J>Q(3,2):
        r=c*c*sum((8*3**i)**2*n2(scale(prod(z,add([1],scale(y,i))),Q(1,3**i))) for i in range(m))/(J-1)
        assert 0<r<1
        assert (J-1)**5/(Q(3807,917504)*k**2*(1-r)**5)+(J-1)*8**4/r<=cost
    assert (J/2)**(2*4**m+4**m-1)<=cost**(4**m-1) or J<=2
    return J


if __name__=='__main__':
    for i in range(1,5):
        for p in [100,1000,10000]:
            J=example(i,p)
            print('modes',i,'amplitude',p,'J floored in millionths:',(10**6*J)//1)
    print('12 exact relaxation tests. The highest doubled harmonic violates the full PDE in each test.')
