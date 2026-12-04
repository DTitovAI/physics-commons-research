"""Check the finite-intensity square-wave kernel against independent phase integration."""
import json
import math
from itertools import product


def kernel(t,x,b,rate):
    period=x+b; k=math.floor(t/period);r=t-k*period
    lo=max(0,r-x);hi=min(r,b)
    e=math.exp(-rate*lo);f=math.exp(-rate*hi)
    plateau=abs(x-r)*e+abs(r-b)*f
    shoulder=2*e*(-math.expm1(-rate*(hi-lo)))/rate
    return math.exp(-rate*k*b)*(plateau+shoulder)/period


def direct(t,x,b,rate):
    period=x+b
    def primitive(s):
        k=math.floor(s/period);return k*b+max(0,s-k*period-x)
    # The exposure is affine between these phase boundaries; integrate that
    # affine exponential exactly, including intervals with constant exposure.
    edges=sorted({0,period,x,(-t)%period,(x-t)%period});total=0
    for u,v in zip(edges,edges[1:]):
        left=max(0,primitive(u+t)-primitive(u));right=max(0,primitive(v+t)-primitive(v))
        low=min(left,right);delta=rate*abs(right-left)
        total+=(v-u)*math.exp(-rate*low)*(-math.expm1(-delta)/delta if delta else 1.0)
    return total/period


def check():
    error=0.;cases=0;bound_tests=0
    for x,b,rate in product((.125,.625,1.5),(.25,.75,1.),(.02,1.,40.,300.)):
        p=x+b
        for j in range(1,121):
            t=j*p/38.;value=kernel(t,x,b,rate)
            error=max(error,abs(value-direct(t,x,b,rate)));cases+=1
            baseline=max(0,x-t)/p
            for delta in (b/20,b/2,b):
                if t>=delta:
                    assert -2e-14<=value-baseline<=math.exp(-rate*delta)+(2+1/math.e)/(rate*p)+2e-14
                    bound_tests+=1
    assert error<1e-12
    return dict(kernel_tests=cases,bound_tests=bound_tests,maximum_absolute_error=error)


if __name__=='__main__':print(json.dumps(check(),indent=2))
