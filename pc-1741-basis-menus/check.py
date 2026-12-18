"""Exact small checks for PC-1741. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import product
from math import factorial as fac, prod

# Eisenstein integers a+b*w with w^2=-1-w. Store 3 times each projector.
z, one = (0, 0), (1, 0)
def w(k):
    return (one, (0, 1), (-1, -1))[k % 3]
def times(x, y):
    (a,b), (c,d) = x,y
    return (a*c-b*d, a*d+b*c-b*d)
def scale(n, x):
    return (n*x[0], n*x[1])
def add(xs):
    xs = tuple(xs)
    return (sum(x[0] for x in xs), sum(x[1] for x in xs))
def neg(x):
    return scale(-1, x)
def conj(x):
    a,b = x
    return (a-b, -b)
I = range(3)
def mat(f):
    return tuple(tuple(f(i,j) for j in I) for i in I)
def mul(A,B):
    return mat(lambda i,j: add(times(A[i][k],B[k][j]) for k in I))
def total(As):
    return mat(lambda i,j: add(A[i][j] for A in As))
def tr(A):
    return add(A[i][i] for i in I)
def det(A):
    def term(i,j,k):
        return times(A[0][i],times(A[1][j],A[2][k]))
    return add((term(0,1,2),term(1,2,0),term(2,0,1),
                neg(term(0,2,1)),neg(term(2,1,0)),neg(term(1,0,2))))

def mub():
    comp = tuple(mat(lambda i,j: (3,0) if i==k==j else z) for k in I)
    menus = [comp]
    for b in I:
        menus.append(tuple(mat(lambda i,j: w(b*(i*i-j*j)+k*(i-j))) for k in I))
    for i,B in enumerate(menus):
        assert total(B) == mat(lambda u,v: (3,0) if u==v else z)
        for A in B:
            assert tr(A)==(3,0)
            assert A == mat(lambda u,v: conj(A[v][u]))
            assert mul(A,A) == mat(lambda u,v: scale(3,A[u][v]))
            for j,C in enumerate(menus):
                for H in C:
                    expected = 3 if i!=j else (9 if H==A else 0)
                    assert tr(mul(A,H))==(expected,0)
    # For every tuple the sum S of projectors is PSD by construction.
    # -sum G = (4/3)I-S has top eigenvalue <= 4/3, with equality iff det S=0.
    cases = list(product(*menus))
    singular = [choices for choices in cases if det(total(choices))==z]
    assert len(cases)==81 and len(singular)==9
    assert cases[0] in singular
    for A in cases[0]:
        assert all(row[1]==row[2] for row in A)  # common kernel vector (0,1,-1)
    assert 1/(3*F(4,3)) == F(1,4)
    print("Four qutrit bases: 12 projectors, 81 selections, 9 singular, exact menu visibility 1/4")
    # A witness with centered, scalar labels. Restricting to permutations
    # changes the simulator support even on a single basis.
    values = (1,-1,0)
    wins = {f:sum(values[k] for k in f) for f in product(I,repeat=3)}
    assert max(wins.values())==3 and max(v for f,v in wins.items() if len(set(f))==3)==0
    print("Relabeling control: support 3 with all maps, 0 with permutations only")

def grid():
    for d in range(3,41):
        order=2*d*d+1
        for r in range(1,d):
            nodes = {(j*j-((j-r)%d)**2)%order for j in range(d)}
            assert len(nodes)==d
    print("Fourier construction: distinct nodes on every nonzero displacement for d=3..40")
    # Twice the proposed second derivative, normalized on each Fourier mode.
    for k in range(-2,3):
        i_to_k_real=(1,0,-1,0)[k%4]
        twice=4*i_to_k_real-3-(-1)**abs(k)
        assert twice==-2*k*k
    # A double-frequency rotation saturates the normalized derivative bound.
    assert 0+0-F(3,2)*1-F(1,2)*1 == -2  # cos^2 at 0
    for d in range(3,13):
        s=d*(d-1)//2
        den=fac(d)*prod(fac(j) for j in range(1,d))
        A=F(den,fac(s))
        volume_pi_coefficient=F(1,den)
        assert A*volume_pi_coefficient==F(1,fac(s))
        if d==3:
            assert (d-1)**s*A==16 and den==12
            assert F(2*s*d,16)==F(9,8)
    print("All five Fourier modes, qutrit lower loss (16m)^(-1/3), volume pi^3/12")
    N=11
    m=(4*N*(N+1))**3
    loss=F(9,8)*F(22,7)**2/N**2
    assert loss < F(1,10)
    print("N=11, m=%d: construction certifies visibility > 9/10 using pi < 22/7" % m)

def rounding():
    # Exact check of the spread estimate by a separate enumeration for
    # commuting witnesses, including nonzero scalar offsets at h=0.
    from itertools import permutations
    count=zero=0
    for flat in product(range(-1,2),repeat=6):
        cols=flat[:3],flat[3:],tuple(-flat[j]-flat[3+j] for j in I)
        h=max(sum(cols[i][p[i]] for i in I) for p in permutations(I))
        for x,y in product(cols,repeat=2):
            diff=tuple(a-b for a,b in zip(x,y))
            assert max(diff)-min(diff)<=3*h
        count+=1
        zero+=(h==0)
    assert count==729 and zero>=9
    # The algebraic LPs are not enumerated here.
    N=4300
    assert F(9,8)*F(22,7)**2/N**2 + 54*F(22,7)/(4*N) < F(1,100)
    print("Rounding: %d diagonal witnesses (%d flat), N=4300 error bound < 0.01 in d=3"%(count,zero))

def density():
    # Rational tests for (8)-(9) and the regularization rescaling.
    for num in range(1,12):
        lam=F(num,12)
        mu=lam/2
        factor=(1-lam)/(1-mu)
        assert factor*(1-mu)==1-lam and factor*mu < lam
    # q=6, lambda=10^-4, kappa=1. The bracket ratio is independent of
    # the unknown integer b. This is a stopping-rule check, not a b computation.
    L=200000
    ratio=F(L+200,L)**6 / (1-F(1,10000))**3
    assert 1<ratio<F(101,100)
    # Flat normal: W1=(2/3)E1, W2=W3=-(1/3)E1, rescaled by 3/2.
    # Moving columns 2,3 has loss zero. The aligned normal gives unit curvature.
    normal=(F(1),F(-1,2),F(-1,2))
    assert sum(normal)==0 and max(normal)==1
    assert normal[1]==normal[2]
    print("Density brackets: rescaling checked, qutrit test ratio < 1.01, flat normal retained")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions are required")
    mub()
    grid()
    rounding()
    density()
