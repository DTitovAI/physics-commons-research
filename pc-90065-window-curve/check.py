"""Reproducible finite checks. Only the printed proof deals with all policies."""
from fractions import Fraction as F
from math import sqrt, isclose


def margins(k, h, b, T, drop):
    assert 1-h <= b <= h/k-1
    lower = (h+b-1)/k
    upper = min(b,(1-h+b-T)/(1-k))
    lam = (lower+upper)/2
    assert 0 < lam < b and h+b-1 < k*lam
    assert h+(1-k)*lam-b+T < 1
    assert drop < 1-h
    assert 2*h+T < 2
    assert h-k*lam+drop-1 < 0
    assert h-k*lam+T-1 < b-lam


def sweep():
    count = 0
    for k in [F(1,100), F(1,5), F(1,2), F(4,5), F(99,100)]:
        plateau = k*(2-k)
        feedback = 2*k/(1+k)
        assert plateau-feedback == k*k*(1-k)/(1+k)
        for f in [F(0), F(1,10), F(1,2), F(999999,1000000)]:
            h = feedback+(plateau-feedback)*f
            for i in range(11):
                b = (1-h)+(h/k-1-(1-h))*F(i,10)
                cap = (1-k)**2
                margins(k,h,b,cap,min(cap,h/k-1-b))
                count += 1
                if k==F(1,2):
                    margins(k,h,b,2-2*h-F(1,10**7),h/k-1-b)
                    count += 1
    print("rational entrance and withdrawal margin tests",count)


def spectral(t):
    s = sqrt(4+9*t*t)
    return (s-2-t)/2,(9*t/s-1)/2


def curve(c):
    lo,hi = .5,1.
    for _ in range(72):
        t = (lo+hi)/2
        p,v = spectral(t)
        if 2-c*((1+t)*v-p) > 0:
            lo=t
        else:
            hi=t
    t = (lo+hi)/2
    p,v = spectral(t)
    value = (2*t-c*p)/(1+t)
    brute = max((2*z-c*spectral(z)[0])/(1+z)
                for z in [.5+i/4000 for i in range(2001)])
    assert brute <= value+1e-12 and value-brute<2e-7
    d = min(c,10/3)
    z,I = d*v,d*(t*v-p)
    extra = 2-z-I
    assert extra >= -1e-12 and isclose(value,I+extra/2,abs_tol=1e-12)
    return min(.75,value)


def exact_example():
    # Q has both jump rates one, r=(-2,1). Check characteristic roots by trace and determinant.
    for t,p,v in [(F(1,2),F(0),F(2,5)), (F(8,9),F(2,9),F(7,10))]:
        assert (p+1+2*t)*(p+1-t)==1 and 2*p > -2-t
        assert (v+2)*(p+1-t)+(p+1+2*t)*(v-1)==0
        c = 2/((1+t)*v-p)
        val = (2*t-c*p)/(1+t)
        assert (c,val)==((F(10,3),F(2,3)) if t==F(1,2) else (F(20,11),F(8,11)))
        assert val == c*(t*v-p)
        print("maximizer", t, "memory coefficient", c, "exponent", val)
    values = [curve(n/60) for n in range(301)]
    assert all(x+1e-12>=y for x,y in zip(values,values[1:]))
    assert isclose(values[0],.75) and isclose(values[-1],2/3)
    assert isclose(curve(20/11),8/11)
    assert .5/spectral(1)[0] < 5/3 < 2/(2*spectral(1)[1]-spectral(1)[0])
    print("spectral envelope, two segment costs and dense grid comparisons",len(values)+1)


if __name__ == "__main__":
    sweep()
    exact_example()
    print("finite checks passed")
