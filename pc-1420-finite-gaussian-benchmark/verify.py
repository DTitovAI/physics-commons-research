"""Certified finite-copy optical Helstrom interval using integer residual bounds."""
from functools import cache
from fractions import Fraction as F
from math import comb, factorial, isqrt
import json
import numpy as np

M, R, I = 4, 130, 9
SCALE = 1 << 74


def gaussian(a, b, c):
    denominator = (1+a)*(1+b)-c*c
    return 1/denominator, 1-(1+b)/denominator, 1-(1+a)/denominator, c/denominator


H0 = gaussian(F(4), F(13,320), F(0))
H1 = gaussian(4+F(1,256), F(13,320), F(33,640))


def ways(copies, photons):
    return 0 if photons < 0 else comb(copies + photons - 1, photons)


def multiplicity(copies, p, q):
    return ways(copies,p)*ways(copies,q) - ways(copies,p-1)*ways(copies,q-1)


@cache
def a_factor(s, i):
    return factorial(i)*factorial(s+i-1)//factorial(s-1)


@cache
def kernel(gauss, s, i, j):
    _, u, v, z = gauss
    return sum((u*v)**k * z**(i+j-2*k) /
               (a_factor(s,k)*factorial(i-k)*factorial(j-k))
               for k in range(min(i,j)+1))


def coefficient(gauss, copies, p, q):
    f, u, v, _ = gauss
    return f**copies*u**p*v**q


def dyadic_entry(rational, radical):
    """Truncate rational times sqrt(radical) to a signed multiple of 1/SCALE."""
    n, d = rational.as_integer_ratio()
    absolute = isqrt((n*n*radical*SCALE*SCALE)//(d*d))
    return absolute if n >= 0 else -absolute


def block(copies, rlimit, ilimit, p, q):
    s = copies+p+q
    size = 1+min(rlimit-p, ilimit-q)
    mult = multiplicity(copies,p,q)
    w0, w1 = (mult*coefficient(h,copies,p,q) for h in (H0,H1))
    T = [[0]*size for _ in range(size)]
    for i in range(size):
        for j in range(i+1):
            value = w1*kernel(H1,s,i,j) - w0*kernel(H0,s,i,j)
            T[i][j] = T[j][i] = dyadic_entry(value, a_factor(s,i)*a_factor(s,j))
    return T


def norm_certificate(T):
    """Return trace-norm estimate and a rigorous absolute error, in units SCALE^-3."""
    n = len(T)
    eigenvalues, vectors = np.linalg.eigh(np.asarray(T, dtype=float)/SCALE)
    lam = [round(float(x)*SCALE) for x in eigenvalues]
    Q = [[round(float(x)*SCALE) for x in row] for row in vectors]
    gram = max(sum(abs(sum(Q[k][i]*Q[k][j] for k in range(n)) -
                       (SCALE*SCALE if i == j else 0)) for j in range(n)) for i in range(n))
    assert gram < SCALE*SCALE
    residual = sum(abs(T[i][j]*SCALE*SCALE -
                       sum(Q[i][k]*lam[k]*Q[j][k] for k in range(n)))
                   for j in range(n) for i in range(n))
    l1 = sum(map(abs,lam))
    return l1*SCALE*SCALE, residual + gram*l1 + n*n*SCALE*SCALE


def tail(copies, cutoff, mean):
    return 1-sum(F(ways(copies,t))*mean**t/(1+mean)**(copies+t) for t in range(cutoff+1))


def sqrt_ceil(x):
    n,d = x.as_integer_ratio()
    return F(isqrt(n*SCALE*SCALE//d)+1,SCALE)


def outward(x, places, upper=False):
    unit = 10**places
    t = x*unit
    value = -((-t.numerator)//t.denominator) if upper else t.numerator//t.denominator
    return f"{value//unit}.{value%unit:0{places}d}"


def run(rlimit=R, ilimit=I):
    estimate, error, full, distinct, largest = 0, 0, 0, 0, 0
    for p in range(rlimit+1):
        for q in range(ilimit+1):
            mult = multiplicity(M,p,q)
            if not mult:
                continue
            t = block(M,rlimit,ilimit,p,q)
            nrm, err = norm_certificate(t)
            estimate += nrm
            error += err
            full += mult*len(t)
            largest = max(largest,len(t))
            distinct += 1
    assert full == comb(M+rlimit,M)*comb(M+ilimit,M)
    err = F(error,4*SCALE**3)
    center = F(1,2)-F(estimate,4*SCALE**3)
    t0,t1 = (tail(M,rlimit,a)+tail(M,ilimit,F(13,320)) for a in (F(4),4+F(1,256)))
    delta = (sqrt_ceil(t0)+sqrt_ceil(t1))/2
    upper = center + err
    lower = center - err - delta
    ratio = upper/lower
    assert err < F(1,10**9) and 0 < lower < upper < F(1,2)
    assert ratio < F(1001,1000)
    return dict(copies=M, cutoff_return=rlimit, cutoff_idler=ilimit, full_compressed_dimension=full,
                distinct_blocks=distinct, largest_block=largest,
                cutoff_measurement_error=[outward(center-err,12),outward(upper,12,True)],
                certified_helstrom_error=[outward(lower,12),outward(upper,12,True)],
                cutoff_measurement_ratio_upper=outward(ratio,12,True),
                contribution_eigensystem_rounding_upper=outward(err,14,True),
                contribution_cutoff_upper=outward(delta,12,True),
                tails_upper=[outward(t,14,True) for t in (t0,t1)])


if __name__ == "__main__":
    print(json.dumps({"small_cutoff":run(),"larger_cutoff":run(245,17)},indent=2))
