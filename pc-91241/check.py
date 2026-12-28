"""Exact checks on dissipation, contraction and singular-direction induction."""
from fractions import Fraction as Q
def layer(t,z): # z = input tangent, t = exponential attenuation exp(-2 eta length)
    # squared sine of the angle difference
    s2=z*z*(1-t)**2/((1+z*z)*(1+(t*z)**2))
    lost=(1-t*t)*z*z/(1+z*z)
    assert 0<=s2<=lost<=1
def rank(p):
    return (1/(1+p*p),p/(1+p*p),p*p/(1+p*p))
def dot(x,y):
    return x[0]*y[0]+2*x[1]*y[1]+x[2]*y[2]
def speed(a,p):
    # exact low projector derivative at y=1
    x,z,t=a; u,v,w=p; f=dot(a,p)
    return (4*(x*u+z*v-f*x),2*((x+t)*v+(u+w)*z-2*f*z),4*(z*v+t*w-f*t))
angles=[Q(i,5) for i in range(-12,13)]
n=0
for a in angles:
    for b in angles:
        P=rank(a); B=rank(b); f=dot(P,B)
        assert dot(speed(P,B),B)==4*f*(1-f)
        for u in angles[::3]:
            C=rank(u)
            assert (dot(speed(P,C),B)-4*f*(1-f))**2<=64*(1-dot(C,B))
            n+=1
print('PASS  exact projector replacement and logistic identities',n)
for z in [Q(i,7) for i in range(91)]:
    for t in [Q(i,64) for i in range(65)]:layer(t,z)
print('PASS  exact chord versus norm loss samples',91*65)
n=0
for i in range(41):
    t=Q(i,41)
    c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
    for j in range(1,11):
        mu=Q(j,10)*c
        for h in range(17):
            w=mu*h/32
            den=c-s*w
            assert den>=mu/2 and 1-den<=s*s+s*w
            assert (mu**2/32)*(s+w)/den <= (mu/16)*(s+w) <= mu/2
            n+=1
print('PASS  exact two-line induction samples',n)
assert 2*Q(5,3)**2<6
assert (2*Q(1,16)**2)/(1-2*Q(1,16)**2)==Q(1,127)
print('PASS  variation constant < 6 and squared-ratio sum factor <= 1/127')
