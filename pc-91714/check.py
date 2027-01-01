"""PC-91714. Rational verification of all comparison margins, no eigenvalue mesh."""
from fractions import Fraction as F

def run():
    # 9 < pi^2 < 10. A short check from Machin's identity, or the
    # classical elementary estimates 3 < pi < 22/7, suffices.
    def atan(q):
        s=sum((-1)**j*F(1,(2*j+1)*q**(2*j+1)) for j in range(4))
        return s, s+F(1,9*q**9)
    a,b=atan(5)
    c,d=atan(239)
    assert 9 < (16*a-4*d)**2 < (16*b-4*c)**2 < 10
    D=F(1,10**6)
    r=F(1,10**6)
    E=D*r
    T=F(3,2)
    # second-order Neumann expansion
    w=F(7,50)
    assert F(1,12)+F(1,18) < w
    c0=F(8,100)
    coeff=(4*c0-w)/30
    assert coeff==F(3,500)
    gap=9-T
    shift=w/gap
    assert shift < F(1,50)
    h=F(1,2)+T*F(1,50)
    rem=w*(F(1,50)+h*h/gap)/81
    assert rem < F(1,5000)
    print('c lower',coeff,'shift/t^2 upper',shift,'remainder/t^4 upper',rem)
    # trapezoid to 1D. Longitudinal lower bound, vertical absorption,
    # mass and both boundary terms. All bounds worsen at delta=D.
    assert F(1,1)/(1+D)-D*E**2-F(1,4) > F(1,4)
    assert F(9,4*E**2)-T/2 > 11
    assert 10+T/2 < 11 and 9-T/2 > 8
    assert 11+T/2 < 12
    trace=2+4*F(7,2)
    assert F(7,2)**2>12 and trace==16
    err=F(1,10000)
    for t in (F(1,2),F(1),F(3,2)):
        # Independently recover the coefficient of the two short sides.
        # On v=1 their combined original contribution is a*(e*h0+e*h1).
        h0,h1=1-D/2,1+D/2
        a=t*E/(2*D)
        assert a==t*r/2 and a*E*(h0+h1)/E==t*r
        assert a!=t*E/2
        loss=3*D*11+D*t+4*t*t*r*r
        gain=(D*11+D*12+t*E**2*D/4+t*r*(1+D)*trace/2)/(1-D)
        assert loss<err and gain<err
        assert t*F(1,1000)*(1+D)*trace/2>err
        print('a',t*r/2,'comparison errors below',err)
    defect=coeff/4-F(1,5000)*(1+(F(1,2)**4+F(3,2)**4)/2)-2*err
    assert defect>F(1,2000)
    print('strict midpoint defect lower',defect,'>',F(1,2000))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    run()
