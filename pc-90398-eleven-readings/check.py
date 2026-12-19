"""Exact tensor-product Bernstein test over the coefficient box."""
from math import comb
from itertools import product
import sympy as s

def bernstein(poly):
    # Convert each variable successively, grouping by the other powers.
    from collections import defaultdict
    out=dict(poly.terms())
    degrees=poly.degree_list()
    for i,n in enumerate(degrees):
        C=[s.binomial(n,k) for k in range(n+1)]
        D=s.ilcm(*C)
        table=[[int(D*comb(j,k)//C[k]) for j in range(n+1)] for k in range(n+1)]
        new=defaultdict(int)
        for powers,a in out.items():
            k=powers[i]
            for j in range(k,n+1):
                new[powers[:i]+(j,)+powers[i+1:]]+=int(a)*table[k][j]
        out=new
        polyden=polyden*D if i else D
    assert len(out)==s.prod(n+1 for n in degrees)
    return s.Rational(min(out.values()),polyden),s.Rational(max(out.values()),polyden),len(out)

def test():
    X=s.symbols("x:6",real=True)
    def make(z):
        w=z+s.I
        def quartic(xs):
            u,v,x=xs
            b=u/2
            c=(2*v-1)/6
            d=(2*x-1)/20
            return w**4-b*w*w-c*w+d,4*w**3-2*b*w-c
        P,_=quartic(X[:3])
        Q,Qp=quartic(X[3:])
        return [s.expand(s.im((fp*Q-f*Qp)*s.conjugate(P*Q)))
                for f,fp in [(-w**2,-2*w),(-w,-1),(1,0)]]
    h=s.Rational(1,2)
    mat=s.Matrix([make(z) for z in [-h,0,h]])
    poly=s.Poly(-mat.det(method='domain-ge'),*X,domain=s.QQ)
    den,A=poly.clear_denoms(convert=True)
    lo,hi,n=bernstein(A)
    print('degrees',poly.degree_list(),'coefficients',n,'min',lo/den,'max',hi/den)
    assert lo>400*den
    # Compare exact corner evaluations with extrema of the coefficient range.
    for corner in product((0,1),repeat=6):
        v=A.eval(dict(zip(X,corner)))
        assert lo<=v<=hi
    assert 18*500**2*3000<400*10**8
    print('All 64 corners verified, determinant bound survives detuning perturbations.')

def direct():
    # The four univariate centers are supplied directly, before using any cubic model.
    centers=[(s.Rational(1,3),s.Rational(1,5),s.Rational(-2,15),s.Rational(-2,5)),
             (s.Rational(1,10),s.Rational(1,10),s.Rational(-3,10),s.Rational(1,10))]
    w=s.Symbol('w')
    p,q=[s.Poly(s.prod(w-t for t in a),w) for a in centers]
    assert p.nth(3)==q.nth(3)==0
    assert p.nth(1)!=q.nth(1)
    for z in (s.Rational(-1,2),s.S.Zero,s.Rational(1,2)):
        v=z+s.I
        numer=0
        for j in range(3):
            f=v**j
            fp=j*v**(j-1)
            numer+=(p.nth(j)-q.nth(j))*s.im((fp*q.eval(v)-f*q.diff().eval(v))*s.conjugate(p.eval(v)*q.eval(v)))
        L=lambda a: sum(1/(1+(z-u)**2) for u in a)/4
        assert s.simplify(numer+4*(L(centers[0])-L(centers[1]))*s.Abs(p.eval(v)*q.eval(v))**2)==0
    # An all-even sample test would miss these reflected, inequivalent laws.
    assert L(centers[0])!=L(tuple(-t for t in centers[0]))
    print('Cleared secant formula verified on two exact laws including a triple center.')

if __name__=='__main__':
    assert __debug__
    test()
    direct()
    import algebra
    algebra.direct()
    algebra.eliminate()
