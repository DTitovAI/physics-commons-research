"""Finite audit of constants in D and F, finite differences in A and marks in E.
This script is separate from the time evolution certificate in verify.py.
It uses exact integers and fractions. It cannot prove the infinite arguments.
"""
from fractions import Fraction as F
from math import comb, factorial, prod
from collections import defaultdict

if not __debug__: raise SystemExit("Assertions required")

def ex(x):
    assert 0<=x<=2
    return sum(x**k/factorial(k) for k in range(21))+x**21/factorial(21)/(1-x/22)

def estimates():
    c=[1,2,2,3,5,9]
    assert all(prod(range(3,j+3))<=2**j*c[j]**2 for j in range(1,6))
    assert 6<2**4
    assert 2*c[1]+2*c[3]==10
    assert 4*c[2]*4+c[4]==37
    assert 2*4*c[2]*4+4*c[3]*4+2*c[5]//3==118
    t=F(1,512)
    assert max(1+40*t,1+152*t,ex(t)*(1+480*t))<2
    assert F(49,20)**2>6 and F(31,4)**2>60
    assert 1+2*(F(49,20)+F(31,4))<27
    # The elementary inequalities 3.14 < pi < 22/7 suffice.
    assert F(26,15)**2>3
    assert (30+18*F(26,15))/(8*F(314,100))<F(5,2)
    assert 6*320*F(22,7)**2<139**2
    assert 4*(27+139)+2+2+1==669 and ex(669*t)<4
    assert (F(4,3)*F(26,15)+3)*F(22,7)**2+4*F(22,7)<81
    assert 4*F(7,4)==7 and 14*9+1==127
    assert 8+4+(2+1)*4==24
    assert 3*81==243
    # Frequency-separated perturbation at the stated energy fraction.
    assert F(12248,10**6)**2>F(3,20000)
    b=F(15594,10**6)+F(400,3)*(F(20,20**3)*F(12248,10**6)+F(587,100)*F(3,20000))
    assert b<F(138,1000)
    print("Gaussian, pressure, bootstrap, stability, patch, transfer and separated-mode constants checked.")

def block():
    for j in range(2,33):
        for l in range(j+1):
            v=sum((-1)**(j-i)*comb(j,i)*i**l for i in range(j+1))
            assert v==(factorial(j) if j==l else 0)
    print("Finite-difference cancellations and top coefficient checked through stage 32.")
    # Exact independent check at finite N, enumerating all frequency sign choices.
    for N in (3,5,8):
        def moments(signs):
            d={0:1}
            res=[]
            for k in range(1,11):
                b=defaultdict(int)
                for p,u in d.items():
                    for l,v in enumerate(signs,N+1):
                        b[p+l]+=u*v
                        b[p-l]+=u*v
                d=b
                if k%2==0:res.append(F(d[0],(2*N)**(k//2)))
            return res
        a=moments([1]*N)
        b=[0]*5
        for r in range(2**N):
            vals=moments([(-1)**((r>>i)&1) for i in range(N)])
            b=[x+y/2**N for x,y in zip(b,vals)]
        assert a[0]==b[0]==1 and all(x>y for x,y in zip(a[1:],b[1:]))
        print("Block size",N,"fourth moment excess",a[1]-b[1])

def legendre():
    # Coefficients in ascending powers via the three term recurrence.
    p,q=[F(1)],[F(0),F(1)]
    def integral(exp):
        return F(0) if exp%2 else F(2,exp+1)
    for n in range(1,42):
        def val(k):return sum(x*integral(k+j) for j,x in enumerate(q))
        assert sum(q)==1 and not any(val(k) for k in range(n))
        if n%2:
            assert all(val(k)==0 for k in range(0,2*n+4,2))
            assert val(n)==F(2**(n+1)*factorial(n)**2,factorial(2*n+1))
        p,q=q,[((2*n+1)*x-n*y)/(n+1) for x,y in zip([F(0)]+q,p+[F(0)]*2)]
    print("Legendre moments and nonzero top moments checked through degree 41.")

def walks():
    # Undamped edge endpoint via signed walk counts rather than Bessel functions.
    d={0:1}
    h,k=[],[]
    for j in range(82):
        if j%2==0:
            h.append(F((-1)**(j//2)*d[0],2**j*factorial(j)))
            if j:
                k.append(F((-1)**(j//2-1)*d[0],2**j*factorial(j-1)))
        e=defaultdict(int)
        for p,v in d.items():e[p+1]+=v;e[p-1]+=v
        d=e
    for j in range(40):
        c=sum(h[i]*k[j-i] for i in range(j+1))
        # J0 J1 = -(J0^2)'/2
        expected=F((-1)**j*(j+1)*comb(2*j+2,j+1),4**(j+1)*factorial(j+1)**2)
        assert c==expected
    print("Undamped periodic odd energy coefficients checked from 3 through 81.")

def forecast():
    t=F(1,512)
    g,b,lam=F(13,10),F(208,100),F(1,4)
    x=lam*t
    assert 1+40*t<F(108,100) and 1+152*t<g
    assert g*(g+b*F(5,4))==F(507,100)
    assert g*(g+b)==F(4394,1000)
    assert F(3,2)<F(5,4)**2 and 4*6*10<4**4
    assert 1-x**2/4-x**4/64/(1-x**2/36)>F(999,1000)
    assert (1-2*t)/2-x**2/16-x**4/384/(1-x**2/48)>F(497,1000)
    assert (1-2*t)*F(999,1000)*F(497,1000)*lam>F(12,100)
    assert F(28867,100000)**2*12<1 and F(14143,10000)**2>2
    assert F(28867,100000)*(1-2*t)-F(14143,10000)*b*g*t/2>F(283,1000)
    assert F(283,1000)**2>F(8,100)
    lower=100*F(12,100)*t
    upper=100*F(507,100)*t**2
    assert lower==F(234375,10**7) and upper<F(1935,10**6)
    assert lower>F(121,10)*upper
    print("Forecast bounds in percentage points at t=1/512:",lower,upper,"ratio",lower/upper)
    scale=F(9999,10000)
    assert F(1,2)<scale<1 and 2*scale**2>1
    assert (1-2*t)*F(999,1000)*F(497,1000)*lam*scale>F(12,100)
    assert F(283,1000)**2*scale**2/2>F(4,100)
    low=100*g*(g+b)*t**2
    assert lower>F(139,10)*low and low<F(1677,10**6)
    print("Low-band upper bound (pp)",low,"ratio",lower/low)
    n=1024
    assert 9*n**3*(2*n**4+1)**3>10**47

if __name__=='__main__':
    estimates()
    block()
    legendre()
    walks()
    forecast()
    print("Finite audit passed.")
