"""Selected exact checks of the spectral criterion. Python 3.9+, SymPy 1.13.
No attempt is made to expand the general table for two qutrits.
"""
from itertools import product
from functools import lru_cache
import sympy as s
x,u,E=s.symbols('x u E') # E = inverse perturbation

def variations(S):
    S=[a for a in S if a]
    return sum(a!=b for a,b in zip(S,S[1:]))

def block(F,d):
    # Univariate version of (2)-(3). Multiplication by x in the power basis.
    X=s.zeros(d)
    for i in range(d-1):X[i+1,i]=1
    for i,a in enumerate(reversed(s.Poly(-s.diff(F,x)*E,x).all_coeffs())):X[i,d-1]=a
    Tr=[s.Integer(d)]
    A=s.eye(d)
    def signature(weight):
        nonlocal A
        W=s.Poly(weight,x)
        while len(Tr)<=2*d-2+W.degree():
            A=(A*X).applyfunc(s.expand)
            Tr.append(A.trace().expand())
        H=s.Matrix(d,d,lambda i,j:sum(c*Tr[i+j+k] for (k,),c in W.terms()))
        C=H.charpoly(u).all_coeffs()
        signs=[int(s.sign(s.Poly(c,E).LC())) for c in C]
        return variations(signs)-variations([a*(-1)**(d-i) for i,a in enumerate(signs)])
    return signature

def negative():
    for f,want in [(x*x,0),(x**4,0),(-x**4,2),(x*x-1,1),((x*x-1)**2,0),
                   ((x*x-1)**2-s.Rational(1,5),2)]:
        sig=block(f,5)
        assert sig(f*f)-sig(f)==2*want
    print("six exact inner tests passed, including a multiple critical point")

def cells():
    # Open unit interval in one coordinate, loss x-t, including boundary t=1.
    for t in [-1,0,1,2]:
        factors=[1-x*x,x-t]
        R=s.prod(factors)
        sig=block(-R*R,7)
        table={mask:sig(R**2*s.prod(g**a for a,g in zip(mask,factors)))
               for mask in product(range(2),repeat=2)}
        count=sum(table.values())/4
        assert count==int(t<1)
        print("outer sign cell x>t, |x|<1:",t,"positive-word count",int(count))
    # Omitting the discriminant test would accept two identical negative roots.
    C=s.diag(-1,-1,1)+x*x*s.eye(3)
    assert (C.det()-(x*x-1)**2*(x*x+1)).expand()==0
    assert s.discriminant(C.charpoly(u).as_expr().subs(x,0),u)==0

def sparse_decoder():
    # GF(128) with x^7+x+1. Recovered counts include repeated signs.
    Q=128
    def mult(a,b):
        c=0
        while b:
            if b&1:c^=a
            b>>=1
            a<<=1
            if a&128:a^=131
        return c
    @lru_cache(None)
    def pw(a,j):
        return 1 if j==0 else mult(a,pw(a,j-1))
    assert len({pw(2,i) for i in range(127)})==127
    D=[0b000000000,0b100010001,0b011010010,0b011010010,0b000001111]
    K=9
    assert Q>2*len(D)*K
    masks=[sum((bin(v & pw(t,j)).count("1")%2)<<j for j in range(K))
           for t in range(Q) for v in range(Q)]
    # Compress repeated finite-field masks to their multiplicities.
    from collections import Counter
    signs=[(-1)**bin(i).count("1") for i in range(1<<K)]
    prefixes={0}
    for l in range(1,K+1):
        mults=Counter(r&((1<<l)-1) for r in masks)
        tab={r:sum(signs[r&w] for w in D) for r in mults}
        counts={}
        for a,b in product(prefixes,range(2)):
            key=a+(b<<(l-1))
            k=sum(mults[r]*tab[r]*signs[r&key] for r in tab)
            c=round(s.Rational(k,Q*Q))
            if c:counts[key]=c
        assert counts==dict(Counter(w&((1<<l)-1) for w in D))
        prefixes=set(counts)
    print("9-letter GF(128) prefix recovery passed at all levels")

def spectral():
    # A zero-diagonal Cayley chart point and all nine correlated spectral directions.
    I=s.eye(9)
    B=s.zeros(9)
    for i in range(9):
        for j in range(i):
            B[i,j]=(i-j)%3+s.I*((i+j)%2)
            B[j,i]=s.conjugate(B[i,j])
    V=((I+s.I*B)*(I-s.I*B).inv()).applyfunc(s.expand)
    assert (V.H*V).applyfunc(s.expand)==I
    assert (-s.I*(V-I)*(V+I).inv()).applyfunc(s.expand)==B
    W=s.diag(*[s.Rational(i,36) for i in range(9)])
    R=(V*W*V.H).applyfunc(s.expand)
    assert R.charpoly().all_coeffs()==W.charpoly().all_coeffs()
    # Strict loss, equality and positive margin with repeated spectral entries.
    psi=s.zeros(9,1)
    psi[0]=psi[4]=1/s.sqrt(2)
    for t,expect in [(s.Rational(1,6),1),(s.Rational(2,11),0),(s.Rational(1,5),-1)]:
        state=(1-t)*I/9+t*psi*psi.T
        PT=s.Matrix(9,9,lambda i,j:state[3*(j//3)+i%3,3*(i//3)+j%3])
        assert s.sign(min(PT.eigenvals()))==expect
    print("9-dimensional rational Cayley inversion and multiplicity-eight calibration passed")

if __name__=='__main__':
    negative()
    cells()
    sparse_decoder()
    spectral()
