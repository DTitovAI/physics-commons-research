"""A rigorous obstruction to the local sufficient conditions, not to rigidity."""
from intervals import *

def strip(t):
    u=geom([side(3),t,t])[0]
    small=side(3)/(sq(u)+side(3))
    big=t/(sq(u)+t)
    g=atan(sqrt(small/3))
    y=(2*PI-3*g)/5
    a=atan(sin(y)/(sqrt(small)*cos(y)))
    b=asin(sqrt((1-small)/(1-big))*sin(a))
    c=HALF-a-b
    def turn(z):
        x=sin(z)/cos(z)
        return x*rel(big*sq(x))
    # C_N*pi/N = sqrt(sin^2(pi/N)+u^2) * (pi/N)/sin(pi/N).
    deficit=(12*sqrt(t+sq(u))*rel(t/(1-t))/sqrt(1-t)-5*(turn(b)+turn(c)))/(1+sq(u))
    return deficit,g,y,a,b,c

def split(l,h):
    if (h-l)*1000>S:
        m=(l+h)//2
        return split(l,m)+split(m,h)
    vals=strip(I(l,h))
    loss,g,y,a,b,c=vals
    if loss>I(1)/1000 and g<PI/4 and y>PI/4 and g+3*y>PI and 2*g+2*y<PI and c>0 and b>0 and a>0:
        return 1
    assert h-l>10**9
    m=(l+h)//2
    return split(l,m)+split(m,h)
if __name__=='__main__':
    n=split(0,side(14).h)
    print('Triangular local test, all N >= 14, intervals',n)
    print('N=14 shortfall times',S,strip(side(14))[0])
