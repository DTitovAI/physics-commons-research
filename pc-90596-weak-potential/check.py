"""Numerical consistency tests only. The theorem uses analytic inequalities."""
from math import exp, expm1, cos, sin, sinh, fsum
def integral(fun,intervals,n):
    def panel(a,b):
        h=(b-a)/n
        return (fun(a)+fun(b)+fsum((2+2*(i%2))*fun(a+i*h)
                                    for i in range(1,n)))*h/3
    return fsum(panel(a,b) for a,b in zip(intervals,intervals[1:]) if a<b)

def h(u):return u+expm1(-u)
def lag(t,u):
    return (h(abs(t-u))+h(t+u))*0.5-h(u)
def filtered(t,z):
    # integral from 0 to infinity of exp(-a) K_t(z+a) da
    if z>=t:return 0.5*lag(t,z)
    b=t-z
    return b-1+(1.25+b/2)*exp(-b)+exp(-z)*(0.25*exp(-t)-0.5)
def primitive(t,u):
    b=min(t,u)
    bare=t*b-b*b/2+exp(-t)*sinh(b)+expm1(-b)
    if u>t: bare+=lag(t,t)*(-expm1(t-u))
    return bare+filtered(t,u)-filtered(t,0)

for t in (0.25,1.,3.):
    for z in (0.,0.1,0.6,1.,3.,4.):
        direct=integral(lambda a:exp(-a)*lag(t,z+a),[0,max(0,t-z),35],2048)
        assert abs(filtered(t,z)-direct)<3e-8
        w=integral(lambda b: filtered(t,b),[0,min(t,z),z],512)
        assert abs(primitive(t,z)-w)<3e-10
        assert 0<=w+1e-12<=z*h(t)+1e-10
print("18 causal convolution and primitive tests passed")
for k in (1.,2.,3.):
    for f in (0.,0.3,1.7,-2.4):
        o=k*f
        def I(fun):
            return integral(lambda u:exp(-k*k*h(u))*fun(u),[0.,4.,40.],8192)
        C=I(lambda u:cos(o*u))
        assert C>0
        j=I(lambda u:-k*(1-exp(-u))*sin(o*u))
        assert abs(j+f*C)<2e-8
        short=I(lambda u:cos(o*u)*(1+exp(-u)-k*k*(1-exp(-u))**2))
        assert abs(short-(1+f*f)*C)<2e-8
        raw=I(lambda u:2*(1-u*k*k*(1-exp(-u)))*cos(o*u))
        derivative=I(lambda u:2*o*u*sin(o*u))
        assert abs(raw-derivative)<2e-8
        if f:assert derivative>0
        else:assert I(lambda u:u*u)>0
print("12 drift, short-time and diffusivity coefficient checks passed")
for k in (1.,2.,3.):
    for t in (0.25,1.,3.,7.):
        def I(fun):return integral(lambda u:exp(-k*k*h(u))*fun(u),[0.,t,40.],4096)
        A=I(lambda u:h(t)+lag(t,u)-2*k*k*(1-exp(-u))*primitive(t,u))
        lower=I(lambda u:h(t)-lag(t,u))
        assert A>lower>0
print("12 zero-drive finite-time lower comparisons passed")
print("Floating-point checks only. No sampled value is an input to the proof.")

# Negative control at zero drive: replace the causal filter by the raw lag.
t=1.
def excess(u):
    b=min(t,u)
    bare=t*b-b*b/2+exp(-t)*sinh(b)+expm1(-b)
    if u>t:bare+=lag(t,t)*(-expm1(t-u))
    return 2*(1-exp(-u))*exp(-h(u))*(bare-primitive(t,u))
assert integral(excess,[0,1,40],4096)>0.01
print("Negative control passed: dropping the filter changes the sampled coefficient by >0.01.")
