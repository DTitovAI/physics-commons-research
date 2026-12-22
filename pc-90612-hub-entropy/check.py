"""Reproduce finite examples and algebra checks. Python >= 3.9, no packages."""
from itertools import product
from math import comb, log, sqrt, sin, cos, acosh, exp
from fractions import Fraction
assert __debug__


def test_cuts():
    # Explicitly count crossed physical-reference pair labels.
    for n in range(2,12):
        m=n//2
        p=list(range(n+1))
        for j in range(1,m+1):
            p[j],p[j+m]=p[j+m],p[j]
        inside=set(range(1,m+1))
        assert sum((i in inside)!=(p[i] in inside) for i in range(n+1))==2*m
        assert p[0]==0 and sorted(p)==list(range(n+1))
    print('Crossed pair counts checked for 2 to 11 leaves.')


def pauli_check():
    # Coefficients are integers in the orthogonal Pauli-string basis.
    # The normalization l1 <= 1 is sufficient for the operator-norm cap.
    for m in range(1,12):
        raw, kept = {}, {}
        denom=(16*4)
        energy=Fraction(0)
        for j in range(1,m+1):
            terms=[(a,b,((7*a+3*b+j)%9)-4) for a,b in product(range(4),repeat=2)]
            assert sum(abs(c) for _,_,c in terms)<=denom
            for a,b,c in terms:
                key=(a,)+tuple(b if k==j else 0 for k in range(1,m+1))
                raw[key]=raw.get(key,0)+c
                if a and b:
                    kept[key]=kept.get(key,0)+c
                    energy+=Fraction(c*c,denom*denom)
        assert {k:v for k,v in raw.items() if sum(t!=0 for t in k)==2}==kept
        assert sum(Fraction(v*v,denom*denom) for v in kept.values())==energy<=m
    print('Projected Pauli trace sums checked on 11 stars.')


def conditional_log():
    # Bell-diagonal spectra with rho_C=I/2, including exact rank changes.
    count=0
    for s in product(range(9),repeat=4):
        if sum(s)!=8:
            continue
        p=[Fraction(k,8) for k in s if k]
        assert sum(t*(2*t) for t in p)<=2
        assert sum(t/(2*t) for t in p)<=2
        assert sum(float(t)*log(float(2*t))**2 for t in p)<=acosh(2)**2 + 1e-12
        count+=1
    print('Conditional moment spectra checked:',count)


def entropy(m,t):
    p=(1+cos(2*t)**m)/2
    return -p*log(p)-(1-p)*log(1-p)


def example():
    c=0.5
    z=exp(-2*c*c)
    limit=2*c*z*log((1+z)/(1-z))
    for m in [1,2,3,7,12,64,256,1024,4096]:
        t=c/sqrt(m)
        z=cos(2*t)**m
        if m<=64:
            overlap=sum(comb(m,j)*cos(2*t*(m-2*j)) for j in range(m+1))/2**m
            assert abs(z-overlap)<1e-13
        derivative=m*sin(2*t)*cos(2*t)**(m-1)*log((1+z)/(1-z))
        h=1e-5/sqrt(m)
        fd=(entropy(m,t+h)-entropy(m,t-h))/(2*h)
        assert abs(fd-derivative)<2e-6*sqrt(m)
        ratio=derivative/sqrt(m)
        assert 0 < ratio <= 2*acosh(2)
    assert abs(ratio-limit)<2e-4
    print('Commuting example: normalized rate at m=4096 %.5f, limit %.5f'%(ratio,limit))
    print('Exact routing lower bound coefficient on sqrt(floor(n/2)): %.6f'%(log(2)/acosh(2)))


def stage():
    # The one-pair conditional bound tested with a tilted two-state transition.
    # Starting in I or non-I, multiply active transitions by z^l.
    count=0
    for z in (Fraction(0),Fraction(1,7),Fraction(1,2),Fraction(15,16)):
        for k,l in product(range(10),repeat=2):
            f=(1-z**k)/2
            for a,b in ((Fraction(1),Fraction(0)),(Fraction(0),Fraction(1))):
                for _ in range(2):
                    a,b=a*(1-f)+b*f/3,a*f+b*(1-f+2*z**l)/3
                assert a+b<=1-(1-z**k)*(1-z**l)/3
                count+=1
    print('Exact pulse pair bounds:',count)

    from math import ceil, log2, asin
    assert 100*(1-exp(-.2))*(1-exp(-2))/3>4
    assert 2*(-.1*log(.1)-.9*log(.9))<log(2)
    for m in (2,3,5,8,17,32,65,128):
        levels=[]
        duration=0
        for j in range(ceil(log2(m))+1):
            p=min(.5,2**j/m)
            L=ceil(200*(j+1)*m/2**j)
            levels.append((1-2*p,L))
            duration+=L*asin(sqrt(p))
        r=0.
        for k,l in product(range(m+1),repeat=2):
            term=comb(m,k)*comb(m,l)/4**m
            for z,L in levels:
                term*=(1-(1-z**k)*(1-z**l)/3)**L
            r+=term
        assert 1.7<r*2**m<2.0001
        assert duration/sqrt(m)<5000
    print('Dyadic return sums checked at eight sizes up to m=128.')


if __name__=='__main__':
    test_cuts()
    pauli_check()
    conditional_log()
    example()
    stage()
    print('All tests passed.')
