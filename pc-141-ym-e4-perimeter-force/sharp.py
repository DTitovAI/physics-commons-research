"""Atomic part of VI. Shift actions before exponentiating. No background quadrature."""
import json
from math import exp,log,fsum,isclose,cosh

def trial(m,lam,n,factor):
    d=2.0**(-n)
    c0=(2**lam-1)/(1-2**(-m))
    c=c0*factor
    t=2*m*c*d**(-m-lam)
    alpha=1/(m-1)
    q=lam/(m+lam)
    assert isclose((1-lam)/(m+lam),(alpha-(1+2*alpha)*q)/(1+alpha),abs_tol=1.e-14)
    rows=[]
    for j in range(1,2*n+24):
        x=2.0**(-j)
        e=x**m/(2*m)
        a=-x/16+e/2
        rows.append((x**(-lam)+t*e,e,a))
    r=min(x[0] for x in rows)
    weights=[exp(r-x[0]) for x in rows]
    def mean(g):
        return fsum(w*g(e,a) for w,(_,e,a) in zip(weights,rows))/fsum(weights)
    de=mean(lambda e,a:e)
    da=mean(lambda e,a:a)
    err=da-t*mean(lambda e,a:(e-de)*(a-da))
    scaled=err/d**(1-lam)
    target=(2**lam-1)/128 if factor==1 else 0
    assert abs(scaled-target)<2.e-6
    result=dict(m=m,lam=lam,n=n,scale=factor,scaled_error=round(scaled,10))
    if lam==1:
        w=t**(1-q)
        def shift(z):
            # Center at the base minimum and at its expectation.
            terms=[r-u-z*w*(e-de) for u,e,a in rows]
            peak=max(terms)
            return peak+log(fsum(exp(v-peak) for v in terms)/fsum(weights))
        test=shift(1)+shift(-1)
        if factor==1:
            expected=2*log(cosh((2*m*c0)**(-1/(m+1))/2))
            assert test>0.01 and abs(test-expected)<1.e-8
        else:
            assert abs(test)<1.e-9
        result["three_time"]=round(test,9)
    return result

print(json.dumps([trial(m,l,n,k) for m,l,n in [(2,1,24),(3,1,24),(4,1,24),
                                               (3,0.5,36),(2,0.75,28)] for k in (1,0.5)]))
