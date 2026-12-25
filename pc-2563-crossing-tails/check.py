"""Independent constant-force crossing check. See review.md for bounds."""
from decimal import Decimal as D, getcontext
from itertools import product

getcontext().prec=65
pi=D('3.1415926535897932384626433832795028841971693993751058209749445923')

def variance(t,g,T):
    return 2*T*(g*t-1+(-g*t).exp())/g**2

def bridge(t,g,T):
    a=(-g*t).exp()
    v=variance(t,g,T)-2*(T*(1-a)/g)**2/(T*(1+a))
    assert abs(v-2*T/g*(t-2*(1-a)/(g*(1+a))))<D('1e-55')
    return v/(g*T*t**3/6)

def log_flux(l,eps,s,g,T,b):
    # Oriented velocity at the start times an end-displacement test.
    t=l/s
    sig=variance(t,g,T).sqrt()
    c=T*(1-(-g*t).exp())/g
    z=(l-eps*b*t)/sig
    assert z>1000
    # Mills ratio with the first omitted term bounding the remainder.
    term=1/z
    mills=term
    for j in range(1,7):
        term*=-(2*j-1)/z**2
        mills+=term
    pref=c/sig+eps*b*mills
    assert pref>0 and abs(13*b*term/z**2)<D('1e-30')*pref
    logG=pref.ln()-z*z/2-(2*pi).ln()/2
    # Cauchy plus an OU oscillation bound on paths with a turning point.
    clock=((2*g*t).exp()-1)/(2*g)
    a=s*s/(8*T*(1-(-g*t).exp())**2)
    d=s*s/(64*g*T*clock)
    err=(24*(T+b*b)).ln()/2-min(a,d)/2
    assert err<logG-100
    return logG

def trial(g,T,b,s,d,verbose=False):
    def h(l,eps=1):return log_flux(l,eps,s,g,T,b)
    est=6*(h(d)-h(1-d))/((1-2*d)*s)
    cplus,cminus=[(h(D(1),eps)+s*s/(2*T))/s for eps in [1,-1]]
    gamma_T=-3*(cplus+cminus)
    drift=T*(cplus-cminus)/2
    rate=gamma_T*drift*b
    thermal=-2*h(d)/s**2
    if verbose:
        print('s=%d  two gaps %.9f  one cut %.9f  drift %.9f  rate %.9f'%
              (int(s),est,gamma_T,drift,rate))
    return max(abs(x-y) for x,y in [(est,g/T),(gamma_T,g/T),(drift,b),
                                     (rate,g*b*b/T),(thermal,1/T)])

g,T,b=map(D,('1.5','0.75','-0.6'))
print('Bridge variance divided by its cubic equivalent')
for t in map(D,('0.1','0.01','0.001','0.0001')):
    ratio=bridge(t,g,T)
    print('t=%s  %.12f'%(t,ratio))
    assert abs(ratio-1)<t*t
print('Constant drive. Expected gamma/T 2, drift -0.6, entropy rate 0.72')
for s in map(D,('10000','100000','1000000','10000000')):
    trial(g,T,b,s,D('0.3'),True)
worst=D(0)
for pars in product(['0.25','2.5'],['0.5','3'],['-1.4','0','0.85'],['0.2','0.45','0.7']):
    g,T,b,d=map(D,pars)
    worst=max(worst,trial(g,T,b,D('1e8'),d))
print('36 cases, maximum absolute error at s=1e8 %.6g'%worst)
assert worst<D('0.00001')
print('PASS. Analytic diagnostics in exact-law examples, no trajectory data.')
