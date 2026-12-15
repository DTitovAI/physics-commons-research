"""Exact six-mode gate and differential certificate, using SymPy 1.14.

Variable u is a formal point on the unit circle. Entries are Laurent
polynomials with real coefficients in Q(sqrt(2)). No sampled angles.
"""
from itertools import combinations, combinations_with_replacement
from sympy import Matrix, Rational as rat, eye, zeros, diag, symbols, sqrt, expand

if not __debug__:
    raise SystemExit("Enable assertions")
u = symbols("u", nonzero=True)
t, I, J = sqrt(2), eye(2), Matrix([[0,1],[1,0]])
Z = diag(1,-1)
S = Matrix([[0,1],[-1,0]])
cs = (u**2+u**-2)/2
si = (u**2-u**-2)/2  # i sin(theta)
Y = (u+1/u)/2*I + (u-1/u)/2*J
metric = J-Z/t  # D^t J D / d for the fixed base D

def block(a,b,c,d):
    return Matrix.vstack(a.row_join(b),c.row_join(d))

def red(a):
    return a.applyfunc(expand)

def check(a):
    assert red(a) == zeros(*a.shape), red(a)

def star(a):
    return a.T.xreplace({u:1/u})

def split(a):
    return a[:2,:2],a[:2,2:],a[2:,:2],a[2:,2:]

# Factor diag(I,D) out on the left of the active matrix (D is the base rotation).
A = red(star(Y)*(-I+t*S)*Y/3)
B = red(star(Y)*(t*I-2*S)/3)
N = t*Y
G = block(A,B,N,I)
check(star(G)*diag(1,1,rat(1,3),rat(1,3))*G-eye(4))
check((J*metric - I/2)*N*B-I)
check(A+B*J*metric*N-I)
check(star(Y)*Y-I)

def pair(x,y):
    return expand((x.T*metric*y)[0])

def full():
    # Put the two active rows and columns in slots 1,3 with helpers 4,5.
    M = eye(6)
    ix = (1,3,4,5)
    for i,r in enumerate(ix):
        for j,c in enumerate(ix):
            M[r,c] = G[i,j]
    count = 0
    for a in (0,1):
        for b in (2,3):
            src = (a,b,4,5)
            for i,j in combinations_with_replacement(range(4),2):
                val = 0
                for k,l in combinations(src,2):
                    p,q = [h for h in src if h not in (k,l)]
                    f = M[i,p]*M[j,q]
                    if i != j:
                        f += M[i,q]*M[j,p]
                    val += f*pair(M[4:,k],M[4:,l])
                target = (-1 if (a,b) == (1,3) else 1) if (i,j) == (a,b) else 0
                assert expand(val-target) == 0, (a,b,i,j)
                count += 1
    print("Exact identity bypasses, active column Gram, P and one-photon equations")
    print("Independent detector extraction,",count,"coefficients as Laurent identities")

def differential(r,h):
    """G changes by G r on the right. Bypass change h is diagonal."""
    a,b,n,k = split(red(G*r))
    dd = expand((J*k.T*metric).trace())
    p = pair(N[:,0],N[:,1])
    dp = expand(pair(n[:,0],N[:,1])+pair(N[:,0],n[:,1])-p*dd)
    L = I-A
    dl = red(b*J*metric*N+B*J*k.T*metric*N+B*J*metric*n-dd*L)
    f = red(a+dl-h)
    m = red(dl*J*L.T-dp/2*B*J*B.T-p*b*J*B.T-2*h*J)
    return expand(dd+h.trace()),f,red(m+m.T)

def witness(r,h):
    g,f,z = differential(r,h)
    a,b,c = cs**2/6,cs/(6*t),cs*si/3
    return expand(g+a*f.trace()+b*(f[1,0]-f[0,1])+c*(f[1,0]+f[0,1])
                  +b*(z[0,0]-z[1,1])/4+(rat(1,4)-a)*z[0,1]-c*z.trace()/4)

def unit(i,j,n):
    b = zeros(n)
    b[i,j] = 1
    return b

def dual():
    H = Matrix(4,4,lambda i,j:witness(unit(j,i,4),zeros(2)))
    for i in range(2):
        assert expand(witness(zeros(4),unit(i,i,2))-(3+cs**2)/6) == 0
    check(H-star(H))
    a,b,c,d = split(H)
    y = cs**2
    check(a-(3-y)/6*I)
    check(d-I)
    check(b*c-(6+13*y-8*y**2)/48*I)
    assert expand(((3-y)/6-rat(1,12))*rat(11,12)
                  -(6+13*y-8*y**2)/48-(1-y)*(37-24*y)/144) == 0
    print("Loss witness, all 18 complex coordinate directions, Hermitian blocks")
    print("Schur complement numerator (1-y)(37-24y)/144, uniform bound 1/12")
    H0 = H.subs(u,1)
    P = rat(6,7)*(rat(5,4)*eye(4)-H0)
    check(P*P-P)
    check(P-star(P))
    assert P.trace() == 2
    X = block(89*t/126*S,-23*t/84*I+rat(10,63)*S,
              23*t/84*I+rat(10,63)*S,-7*t/36*S)
    check(X+star(X))
    g,f,z = differential(X-P,zeros(2))
    check(f.subs(u,1))
    check(z.subs(u,1))
    assert g.subs(u,1) == -rat(1,6)
    print("Sharp tangent at theta=0, rank 2, log amplitude derivative -1/6")

def adjugate_case():
    # D^2/d = I+S/t, O = D (2t I+S)/sqrt(3)
    T = (2*t*I+S)/sqrt(3)
    check(star(T)*T/3-I)
    OK = 2*I-S/t  # O^t K
    OJO = T.T*metric*T
    def op(x):
        return red(rat(2,9)*(OK*x*OK.T-x[0,1]*OJO))
    check(op(I)-I)
    check(op(Z)-(7*Z+4*t*J)/9)
    check(op(J)-(t*Z+5*J)/9)
    print("Fixed-block operator, eigenvalues 1, 1, 1/3")

if __name__ == "__main__":
    full()
    dual()
    adjugate_case()

