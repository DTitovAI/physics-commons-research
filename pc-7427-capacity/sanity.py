"""Finite checks on physical rows and scale inequalities. No SPDE simulation."""
from fractions import Fraction as F
from math import ceil, sqrt, sin, pi


def signed_rows():
    # Remove a common sin(pi*t)/pi and calculate the projection exactly.
    count=0
    for n in [2,3,4,7,16,29,64]:
        for l in [max(1,int(n**.25)), n]:
            for r in [n,n**2,n**6]:
                for x in [-r-F(1,3),n+r+F(1,3)]:
                    a=[F(1,x-j) for j in range(n)]
                    raw=[u*(-1)**j for j,u in enumerate(a)]
                    residual=[]
                    for k in range(0,n,l):
                        group=raw[k:k+l]
                        mean=sum((-1)**j*z for j,z in enumerate(group,k))/len(group)
                        part=[z-mean*(-1)**j for j,z in enumerate(group,k)]
                        assert sum((-1)**j*z for j,z in enumerate(part,k))==0
                        assert max(map(abs,part))<=F(l,r*r)
                        assert sum(z*z for z in group)==sum(z*z for z in part)+len(group)*mean**2
                        residual+=part
                    assert len(residual)==n
                    if l==n:
                        assert sum(x*x for x in residual)<sum(x*x for x in raw)
                    count+=1
    print('Exact signed sinc residual and energy checks', count)


def scales():
    # Powers of B or T are represented by their exponents.
    order=F(1,4)
    amplitude=F(3,5)
    assert 1+order>2*amplitude and 3*order<1
    freq=F(3,4)
    assert amplitude-freq<0
    assert F(1,5)+F(1,2)-F(3,2)*freq<0
    assert 1-3*freq<0
    assert -1+F(2,3)<0
    gap=F(3,4)
    assert F(3,2)-2*3*freq==-3
    assert F(3,2)-3*freq==-gap
    assert F(5,3)-2*gap<=F(3,2)
    shell=max(-gap,F(1,2)-3*gap/2)
    far=1+2*(F(1,4)+shell)
    assert far==F(1,4) and (1+far)/2<=gap
    assert F(1,2)+1+max(-6,F(1,2)-9)==-F(9,2)
    assert 2*amplitude*2<4
    assert 5-2*5==-5
    # Log2 size checks for the bare powers. Fixed channel constants excluded.
    for n in [16,32,128,1024,65536]:
        b,N,K,d=n**2,n**4,n**5,n**6
        assert 4*N+b+4*(N-b)-2*d < -N
        assert 4*N+b-K < -N
        assert 4*N+b-d < -N
        assert b-K < -2*N and K-2*d < -2*N
    print('Localization, flux, far-field, deletion and mesh exponent checks passed')


def trace_mass():
    # Sanity check the circular forcing normalization in physical units.
    for b in [3,7,31,63]:
        modes=range(-(b//2),b//2+1)
        assert sum(F(1,b) for l in modes)==1
        assert sum(F(2*l,b)**2 for l in modes)/b==(1-F(1,b*b))/3
    # Sinc basis tail on an interval. Sum both infinite tails by the integral test.
    def k(x):
        return 1. if x==0 else sin(pi*x)/(pi*x)
    for x in [0.,.25,1.5,-.75,9.25]:
        for K in [32,64,128]:
            defect=1-sum(k(x-j)**2 for j in range(-K,K+1))
            assert -1e-12<defect<=2/(pi*pi*(K-abs(x)))+1e-12
    print('Noise variance and finite sinc column checks passed')


if __name__=='__main__':
    assert __debug__
    signed_rows()
    scales()
    trace_mass()
