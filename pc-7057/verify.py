"""Reproducible finite checks for the written PC-7057 rate theorem. Requires NumPy."""

from fractions import Fraction as F
from itertools import product
import json
from math import floor, prod

import numpy as np


def words(n):
    return list(product((0, 1), repeat=n))


def kron(factors):
    result = np.ones(1)
    for v in factors:
        result = np.kron(result, v)
    return result


def posterior_tests():
    cases = []
    for n in (3, 4, 5, 6):
        xs = words(n)
        independent = [F(i+1, n+3) for i in range(n)]
        cases.append((xs, [prod(p if bit else 1-p for p, bit in zip(independent, x)) for x in xs]))
        # Even parity gives exact pairwise independence with a global constraint.
        cases.append((xs, [F(2, 2**n) if sum(x) % 2 == 0 else F(0) for x in xs]))
        # H. Abdulsater, issue 256, Proposition 1. All marginals equal 1/n.
        cases.append((xs, [F(n-1, 2*n) if sum(x) == 0 else
                           F(1, n**2) if sum(x) <= 2 else F(0) for x in xs]))
        cases.append((xs, [F(1, 2) if x[:-1] == (1,)*(n-1) else F(0) for x in xs]))
    tested, exact_pairs, worst_residual = 0, 0, 0.0
    for xs, masses in cases:
        n = len(xs[0])
        assert sum(masses) == 1
        bias = [sum(q*x[i] for x, q in zip(xs, masses)) for i in range(n)]
        center = [int(b > F(1, 2)) for b in bias]
        ds = [tuple(int(x[i] != center[i]) for i in range(n)) for x in xs]
        ps = [min(b, 1-b) for b in bias]
        m = sum(ps)
        for i in range(n):
            for j in range(i):
                assert sum(q*d[i]*d[j] for d, q in zip(ds, masses)) == ps[i]*ps[j]
                exact_pairs += 1
            assert sum(q*d[i]*(sum(d)-1) for d, q in zip(ds, masses)) == ps[i]*(m-ps[i])
        for u in (0.07, 0.22, 0.42):
            b = np.sqrt(1-u*u)
            v = (np.array([1., 0.]), np.array([b, u]))
            p = np.asarray(ps, dtype=float)
            q = np.asarray(masses, dtype=float)
            d = np.asarray(ds, dtype=float)
            T = np.column_stack([kron(v[bit] for bit in x) for x in xs]) * np.sqrt(q)
            site_vectors = [v[a] for a in center]
            rows = [kron(site_vectors)]
            cols = [np.sqrt(q)]
            diag = [sum(q * b**d.sum(axis=1))]
            for i, pi in enumerate(p):
                if pi == 0:
                    continue
                factors = site_vectors.copy()
                factors[i] = (v[1-center[i]] - b*v[center[i]])/u
                rows.append(kron(factors))
                cols.append(np.sqrt(q)*(d[:, i]-pi)/np.sqrt(pi*(1-pi)))
                conditional = sum(q*d[:, i]*b**(d.sum(axis=1)-1))/pi
                diag.append(u*np.sqrt(pi*(1-pi))*conditional)
            U, V = np.column_stack(rows), np.column_stack(cols)
            observed = np.diag(U.T @ T @ V)
            residual = max(np.max(np.abs(U.T@U-np.eye(U.shape[1]))),
                           np.max(np.abs(V.T@V-np.eye(V.shape[1]))),
                           np.max(np.abs(observed-diag)))
            worst_residual = max(worst_residual, float(residual))
            assert residual < 2e-12
            assert np.linalg.svd(T, compute_uv=False).sum() + 2e-12 >= sum(diag)
            assert sum(diag) + 2e-12 >= b**float(m)*(1+u*float(m))
            tested += 1
    return {"posterior_laws": len(cases), "exact_off_diagonal_pair_moments": exact_pairs,
            "trace_norm_tests": tested, "max_basis_or_matrix_element_residual": worst_residual}


def exact_block_tests():
    count, rows, largest_k = 0, 0, 0
    # Rational unit vectors with a range of nontrivial block sizes.
    for numerator in (5, 9, 13, 19, 27):
        A = F(numerator*numerator-1, numerator*numerator+1)
        B = F(2*numerator, numerator*numerator+1)
        assert A*A+B*B == 1
        t, s = B/A, 2*A*B
        for k in range(1, floor(1/(2*t))+1):
            w = A**(2*k)*(2-(1+t)**k)**2
            assert F(1, 12) < w < 1
            if k == 1:
                assert w == 1-s
            N = 2**k
            # Exact Walsh measurement with a minus sign on every nonzero basis vector.
            # Its Born law depends only on x XOR outcome, with normalizer 2**k.
            coeff = [A**(k-z.bit_count()) * B**z.bit_count() * (-1 if z else 1) for z in range(N)]
            law = [sum(v*(-1 if (z & delta).bit_count() % 2 else 1)
                       for z, v in enumerate(coeff))**2/N for delta in range(N)]
            assert sum(law) == 1
            a = min(law)
            assert N*a == w
            star = F(1, N)
            for x in range(N):
                distribution = [law[x ^ y] for y in range(N)]
                residual = [(value-w*star)/(1-w) for value in distribution]
                assert min(residual) >= 0 and sum(residual) == 1
                assert all(w*star+(1-w)*value == target for value,target in zip(residual,distribution))
                rows += 1
            count += 1
            largest_k = max(largest_k, k)
    return {"exact_exclusion_measurements": count, "exact_probability_rows": rows,
            "largest_exact_block": largest_k}


def joint_measurement_tests():
    rng = np.random.default_rng(7057)
    A, B = 399/401, 40/401
    v = (np.array([A, B]), np.array([A, -B]))
    total, worst = 0, 0.0
    for k, exterior in ((1, 2), (2, 1), (3, 2), (4, 1)):
        w = A**(2*k)*(2-(1+B/A)**k)**2
        N = 2**(k+exterior)
        for outcomes in (2, 5, N+3):
            # A Haar isometry followed by coarse graining gives joint finite POVMs,
            # including cases with fewer and with more outcomes than dimensions.
            dim = max(N+2, 2*outcomes)
            z = rng.normal(size=(dim, N)) + 1j*rng.normal(size=(dim, N))
            iso = np.linalg.qr(z)[0]
            for y in words(exterior):
                V = np.column_stack([kron(v[bit] for bit in x+y) for x in words(k)])
                fine = np.abs(iso@V)**2
                P = np.vstack([fine[o::outcomes].sum(axis=0) for o in range(outcomes)])
                a = P.min(axis=1)
                C = a.sum()
                assert C + 1e-12 >= w
                star = a/C
                full = (P-w*star[:, None])/(1-w)
                assert full.min() >= -1e-12
                err = max(np.max(np.abs(full.sum(axis=0)-1)), abs(star.sum()-1),
                          np.max(np.abs(w*star[:, None]+(1-w)*full-P)))
                assert err < 2e-12
                worst = max(float(err), worst)
                total += P.shape[1]
    return {"joint_born_probability_rows": total, "max_normalization_or_mixture_residual": worst}


def scaling_tests():
    tested = 0
    for t in [F(1, k) for k in range(3, 240)] + [F(41, 100)]:
        s = 2*t/(1+t*t)
        for n in (1, 2, 7, 19, 51, 200, 1000):
            k = min(n, floor(1/(2*t)))
            w = (2-(1+t)**k)**2/(1+t*t)**k
            risk = w*k/(2*n)
            assert F(1, 72)*min(1, 1/(n*s)) <= risk
            assert risk <= min((1-s)/2, max(6, 2/s)/n)
            tested += 1
    return {"exact_parameter_pairs": tested}


if __name__ == "__main__":
    print(json.dumps({"posterior": posterior_tests(), "block": exact_block_tests(),
                      "joint_measurements": joint_measurement_tests(), "scaling": scaling_tests()},
                     indent=2))
