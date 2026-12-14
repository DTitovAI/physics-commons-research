"""Independent floating-point diagnostics for (3), off the singular sets."""
import math as m
assert __debug__
def D(x,y):
    return m.cosh(x)-m.cos(y)
def L(s,y,z,d):
    return m.log(D(s,y))-(m.log(D(z-s,d+y))+m.log(D(z-s,d-y)))/2
def P(s,y):
    return m.sinh(s)/D(s,y)
def diff(f,x):
    h=1.e-5
    return (f(x+h)-f(x-h))/(2*h)
count=0
for s in [.17,.39,1.,1.6]:
    for y in [.15,.37,1.,1.9,3.]:
        for z in [.07,.11,.5,1.2]:
            for d in [.04,.12,.65,2.,2.7]:
                ls=diff(lambda t:L(t,y,z,d),s)
                lz=diff(lambda t:L(s,y,t,d),z)
                assert abs(ls+lz-P(s,y))<1.e-7
                for a in (.4,2/3,1.):
                    Q=lambda t:-m.expm1(-a*t)/a
                    G=lambda t:L(s,y,t,d)+t-Q(t)*(1+P(s,y))
                    # d_z G + aG = -d_s L + a(z+L)
                    assert abs(diff(G,z)+a*G(z)+ls-a*(z+L(s,y,z,d)))<1.e-7
                    count+=1
print(count,"off-diagonal finite differences passed")
