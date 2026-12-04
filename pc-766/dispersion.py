"""Check the Lorentzian-closure onsets, boundaries and the reentrance example."""
from fractions import Fraction as F
import sympy as S


def threshold(x,y,d):
    stationary=x*(d*d+y*y)/d
    oscillatory=2*d*(x+d)+2*d*y*y/(x+d)
    return min(stationary,oscillatory)


if __name__=='__main__':
    s,p,x,y,d=S.symbols('s p x y D')
    poly=S.Poly((s+x)*((s+d)**2+y**2)-p*(s+d),s)
    _,a,b,c=poly.all_coeffs()
    ps=x*(d*d+y*y)/d
    ph=2*d*(x+d)+2*d*y*y/(x+d)
    assert S.factor(c-d*(ps-p))==0
    assert S.factor(a*b-c-(x+d)*(ph-p))==0
    assert S.factor(b.subs(p,ph)-((x-d)*y*y/(x+d)-d*d))==0
    assert S.factor(ps-ph-(x+2*d)*((x-d)*y*y-d*d*(x+d))/(d*(x+d)))==0
    for v in [F(1),F(3,2),F(3),F(5)]:
        crit=threshold(3,3,v)
        print('D',str(v),'critical drive',str(crit),'at p=19',
              'unstable' if F(19)>crit else 'stable')
    hop=S.factor((ph-19).subs({x:3,y:3})*(3+d))
    print('Hopf return to stability:',hop,'= 0')
    print('stationary crossings:',S.solve((ps-19).subs({x:3,y:3}),d))
