"""Exact supplementary checks for the interval and the tilted-trine formulas."""
from fractions import Fraction as F
def verify():
    # All identities below are polynomials over Q checked by exact interpolation.
    # The equations after denominator clearing have degree <= 8 (see the note).
    for j in range(21):
        c=F(2,5)+F(3,20)*F(j,20)
        s=1-c*c; h=1-2*c*c; k2=h/(1-c)**2
        a=c/(1-c); b=h/(1-c)
        w=c/(1+c); u=1/(1+c)
        assert w*a+u*b==1
        assert k2*(w/a+u*c*c/b)==k2*u*s/b==1
        Z=lambda q:(6-3*q-k2/q)/2
        assert w*Z(a)+u*Z(b)==F(1,2)
        assert all(q/2 + (k2/(2*q)+Z(q))/3==1 for q in (a,b))
        D=c*c/h
        assert c*c*D+s*(1-D)==h
        assert (w*c+u*h)==(1-c)
    q=F(9800,13749)**2
    def margin(c):return q*(1-2*c*c)-(1-c)**2
    L=[F(4511343651,10**10),F(4511343652,10**10)]
    U=[F(5408759231,10**10),F(5408759232,10**10)]
    assert margin(L[0])<0<margin(L[1]) and margin(U[0])>0>margin(U[1])
    print('PASS tilted-trine identities and root brackets', L,U)
    for t in (F(113,250),F(1,2),F(27,50)):
        assert margin(t)>0
        if t!=F(1,2):assert max(t,1-t)>q
        print('c =',t,'local through v^2 =',F(49,100)**2*(1-2*t*t)/(1-t)**2)
if __name__=='__main__':verify()
