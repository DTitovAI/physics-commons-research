"""Exact finite identities used by the two written two-qutrit proofs."""
import itertools
import json

import sympy as s


def main():
    t = s.symbols("t", real=True)
    w = (4*t-3)/12
    t0 = 3*s.sqrt(2)/4
    p0 = 3/(3+s.sqrt(2))
    old = 1-1/s.sqrt(10)
    appt = 9*(10-s.sqrt(17))/83
    # Independently build commuting coordinate representatives using the
    # actual two-plane slice construction, including a nondiagonal L.
    eye = s.eye(9)
    e = [eye[:,j] for j in range(9)]
    L = [(e[0]+s.I*e[4])/s.sqrt(2),(e[1]-e[3])/s.sqrt(2)]
    q = e[8]*e[8].H
    pl = sum((a*a.H for a in L),s.zeros(9))
    extra = [(e[2]+e[6])/s.sqrt(2),(e[5]+s.I*e[7])/s.sqrt(2)]
    P = pl + sum((a*a.H for a in extra),s.zeros(9))
    assert P*P == P and P.trace() == 4 and P*q == s.zeros(9)
    assert P*pl == pl and pl*q == s.zeros(9)
    T = eye-q+2*pl
    assert T.trace() == 12 and (T*T).trace()==24 and (P*T).trace()==8
    B = eye+t*P-w*T
    assert s.simplify(B.trace()-12)==0
    assert s.simplify(8*(B*B).trace()-B.trace()**2-(32*t*t-36)/3)==0
    assert s.simplify((32*t0*t0-36)/3)==0 and s.simplify(9/(9+4*t0)-p0)==0
    assert bool(appt < p0) and bool(p0 < old)

    # The six Pauli eigenvectors on a two-plane form an exact projective
    # 2-design. In an arbitrary orthonormal basis their second moment is
    # (I+swap)/6, which is the only moment used in the averaging argument.
    u,v = s.eye(2)[:,0],s.eye(2)[:,1]
    six=[u,v]+[(u+phase*v)/s.sqrt(2) for phase in (1,-1,s.I,-s.I)]
    moment=sum((s.kronecker_product(a*a.H,a*a.H) for a in six),s.zeros(4))/6
    flip=lambda n: s.Matrix(n*n,n*n,lambda i,j:int(i//n==j%n and i%n==j//n))
    assert moment==(s.eye(4)+flip(2))/6
    a=s.symbols("a",real=True)
    purity_difference = a*a+(1-a)**2-s.Rational(5,9)
    assert s.expand(purity_difference-2*(a-s.Rational(1,3))*(a-s.Rational(2,3)))==0
    # Order chamber: use step spectra (first k entries 1/k, rest zero).
    # All vertices after cutting by s_3<=1/2 consist of retained simplex
    # vertices or intersections of an edge with the cutting hyperplane.
    step=[s.Matrix([s.Rational(1,k)]*k+[0]*(9-k)) for k in range(1,10)]
    s3=lambda z:sum(z[:3]);half=s.Rational(1,2)
    verts=[z for z in step if s3(z)<=half]
    for x,y in itertools.combinations(step,2):
        if (s3(x)-half)*(s3(y)-half)<0:
            a=(half-s3(y))/(s3(x)-s3(y))
            verts.append(a*x+(1-a)*y)
    maxima=[max(sum(z[:r]) for z in verts) for r in range(1,5)]
    assert maxima==[s.Rational(1,3),s.Rational(5,12),half,s.Rational(2,3)]

    omega=(e[0]+e[4]+e[8])/s.sqrt(3)
    psi=(e[0]+e[4])/s.sqrt(2)
    pt=lambda M:s.Matrix(9,9,lambda i,j:M[3*(i//3)+j%3,3*(j//3)+i%3])
    assert pt(3*omega*omega.H)==flip(3)
    assert flip(3).eigenvals()=={s.S(-1):3,s.S(1):6}
    rho=(eye+3*psi*psi.H)/12
    anti=(e[1]-e[3])/s.sqrt(2)
    fail=-s.Rational(1,24)
    assert rho.eigenvals()=={s.Rational(1,3):1,s.Rational(1,12):8}
    assert pt(rho)*anti==fail*anti
    print(json.dumps(dict(
        verified=True, white_noise_new=str(p0), comparison_decimals=list(map(float,[old,p0,appt])),
        chamber_top_sums=list(map(str,maxima)), swap_negative_multiplicity=3,
        partial_transpose_example=str(fail), finite_purity_moment=True,
    ),indent=2))


if __name__=="__main__":
    main()
