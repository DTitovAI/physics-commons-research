"""Helicity-zero invariant factors of local polynomial curvature actions in flat space."""
import json
from pathlib import Path
import sympy as S
from sympy.matrices.normalforms import smith_normal_decomp

z,w=S.symbols('z w')
Z=w*w-1


def scalar_block(f,g,k=1):
    v=S.Matrix([k*k,2*z])
    t=S.Matrix([k*k,-z])
    return 2*f*v*v.T+S.Rational(2,3)*g*t*t.T


def monic(e):
    return S.Poly(e,z,domain=S.QQ).monic().as_expr() if e!=0 else S.Integer(0)


def invariant_factors(f,g):
    if not (f or g):
        return S.Integer(0),S.Integer(0)
    h=S.gcd(f,g)
    ff,gg=S.cancel(f/h),S.cancel(g/h)
    delta=int((3*ff+gg).subs(z,0)==0)
    return monic(h*z**delta),monic(S.cancel(z**(2-delta)*f*g/h))


def encode(e,var):
    p=S.Poly(e,var,domain=S.QQ)
    return [[int(v.p),int(v.q)] for v in reversed(p.all_coeffs())]


def model(a):
    f=z+a
    b=scalar_block(f,S.Integer(1))
    d,u,v=smith_normal_decomp(b.applyfunc(S.expand),domain=S.QQ.poly_ring(z))
    norm=S.diag(*[1/S.Poly(d[i,i],z).LC() for i in range(2)])
    d,u=norm*d,norm*u
    assert (u*b*v-d).applyfunc(S.expand)==S.zeros(2)
    assert tuple(S.expand(d[i,i]) for i in range(2))==invariant_factors(f,S.Integer(1))
    def encoded_matrix(m):
        return [[encode(m[i,j].subs(z,Z),w) for j in range(2)] for i in range(2)]
    return {'spin2':encode(z*z,z),'spin0':encode(6*z*z*f,z),
            'helicity1':encode(Z,w),'helicity2':encode(Z*Z,w),
            'helicity0':{'factors':[encode(d[i,i].subs(z,Z),w) for i in range(2)],
                         'left':encoded_matrix(u),'right':encoded_matrix(v)}}


def checks():
    cases=[(1,0),(0,1),(z+1,-3),(z*z,z),(z*(z+2),z*(z+2)*(z-6)),
           (z*(z*z-1),z*(3+z)),((z-3)**2,2*(z-3)**3),
           (z**2+z+1,z*z-2*z-3),(0,0)]
    for f,g in cases:
        f,g=S.sympify(f),S.sympify(g)
        for k in (1,S.Rational(3,2),7):
            b=scalar_block(f,g,k)
            divisors=invariant_factors(f,g)
            gcd=monic(S.gcd_list(list(b)))
            assert gcd==divisors[0]
            assert monic(b.det())==monic(S.expand(divisors[0]*divisors[1]))
    print('verified the determinantal divisors for',len(cases),'families and three nonzero momenta')
    a=S.Rational(-1,3)
    d=scalar_block(z+a,S.Integer(1)).diff(z).subs(z,0)
    assert d.det()==-4
    print('tuned positive-frequency slope in z at k=1',d.tolist(),'det',d.det())


if __name__=='__main__':
    checks()
    out={'suite':'mixed_six','a':[-1,3],
         'control':model(S.Rational(1,2)),'candidate':model(S.Rational(-1,3))}
    for k in ('control','candidate'):
        print(k,'scalar factors in ascending omega coefficients',out[k]['helicity0']['factors'])
    sub=Path(__file__).parent/'submission'
    sub.mkdir(exist_ok=True)
    (sub/'certificate.json').write_text(json.dumps(out,indent=2)+'\n')
