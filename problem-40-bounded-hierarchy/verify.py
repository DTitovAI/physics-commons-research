"""Rational checks for the layer norm, hierarchy and interval exclusions."""
from fractions import Fraction as Q


def profile():
    # f(s) = (3/2)(1-s^2) on [0,1]
    f = [Q(3,2), Q(0), Q(-3,2)]
    assert sum(a/(i+1) for i,a in enumerate(f)) == 1
    pairs = [(i,j,a*b) for i,a in enumerate(f) for j,b in enumerate(f)]
    d = sum(c/(2*(i+j+1)) for i,j,c in pairs)
    # 1/12 integral_{0<x<y<1} f(x) f(y) x^3 (3y-x) dx dy
    c = sum(a*(Q(3,i+4)-Q(1,i+5))/(12*(i+j+6)) for i,j,a in pairs)
    assert (d,c)==(Q(3,5),Q(47,17920))
    a5 = 5**5*(d/4)**4*c
    # coefficient of Pe^(6/11) in the one-band inequality, raised to 11.
    c11 = (Q(10,11)**10)*a5**2*Q(2,3)**2/33
    assert Q('0.22867')**11 < c11 < Q('0.22868')**11
    print('D, C, a^5, band coefficient^11:',d,c,a5,c11)
    assert c11*10**36 < 429**11 and c11*10**42 < 1505**11
    return a5


def interval(a5, power, J, k, side, r0):
    e = J-1
    x = e**5/(a5*k*k*power**2)/(1-r0)**5
    y = e*k**4/(power**2*r0)
    ds = -2*x+4*y
    dr = 5*x/(1-r0)-y/r0
    assert ds*side > 0
    lower = x+y+min(-r0*dr, (1-r0)*dr)
    assert lower > 1
    print('Pe', power, 'Nu >=',J, 'k', '<=' if side<0 else '>=', k,
          'excluded. Tangent minimum floored in millionths:',lower*10**6//1)


def hierarchy():
    exponent = Q(0)
    lost = Q(0)
    for i in range(1,41):
        exponent = (3+exponent)/4
        assert exponent == 1-Q(1,4**i)
        assert 2*exponent/(2+exponent)==Q(2*(4**i-1),3*4**i-1)
        lost += Q(3*(i-1),4**i)
        assert lost < Q(1,3)
        if i<5:
            print('rank',i,'power exponent',2*exponent/(2+exponent))


if __name__=='__main__':
    hierarchy()
    a5 = profile()
    for p,J,lo,rlo,hi,rhi in [
        (10**6,'364.292065',42,'0.01548',150,'0.27764'),
        (10**7,'1368.294503',121,'0.02526',313,'0.22227')]:
        interval(a5,p,Q(J),lo,-1,Q(rlo))
        interval(a5,p,Q(J),hi,1,Q(rhi))
