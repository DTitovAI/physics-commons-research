"""Numerical stress tests of the matrix inequalities and an exact four-spin scope control."""
from fractions import Fraction as F
from itertools import combinations
import json
import math

import numpy as np


def tensor(factors):
    out = np.ones((1, 1))
    for f in factors:
        out = np.kron(out, f)
    return out


def ground(n):
    a = np.zeros((2**n, 2**n))
    a[0, 0] = 1
    return a


def density(dim, rng):
    k = int(rng.integers(1, dim+1))
    v = rng.normal(size=(dim, k)) + 1j*rng.normal(size=(dim, k))
    v = v @ v.conj().T
    return v / np.trace(v)


def placed(x, subset, n, q):
    rest = tuple(i for i in range(n) if i not in subset)
    order = subset + rest
    local = tensor([x] + [np.diag([q, 1-q])] * len(rest))
    perm = [order.index(i) for i in range(n)]
    return local.reshape([2]*(2*n)).transpose(perm + [i+n for i in perm]).reshape(2**n, 2**n)


def entropy(x):
    eig = np.linalg.eigvalsh(x)
    assert eig.min() > -5e-13
    eig = eig[eig > 2e-15]
    return float(-np.sum(eig*np.log(eig)))


def ensembles(n, q, p, states):
    zero = np.zeros((2**n, 2**n), dtype=complex)
    b, star = zero.copy(), zero.copy()
    defect = 0.
    for i, w in p.items():
        defect += w*(1-states[i][0, 0].real)
        if len(i) < n:
            b += w*placed(states[i], i, n, q)
            star += w*placed(ground(len(i)), i, n, q)
    full = tuple(range(n))
    t = p[full]
    return b, star, b+t*states[full], star+t*ground(n), defect


def scope_control():
    # All six singlet pairs of four spins, each of weight 1/6, with Q=I/2.
    bell = np.array([1, 0, 0, 1])
    p01 = np.kron(F(1, 2)*np.outer(bell, bell), np.eye(4, dtype=int))
    total = np.zeros((16, 16), dtype=object)
    s = np.zeros(16, dtype=int)
    s[0] = 3
    for j in (1, 2, 3):
        order = [0, j] + [k for k in (1, 2, 3) if k != j]
        perm = [order.index(k) for k in range(4)]
        total += p01.reshape((2,)*8).transpose(perm+[k+4 for k in perm]).reshape(16, 16)
        s[8 + 2**(3-j)] = 1
    ypt = (F(3, 2)*np.eye(16, dtype=int) - total)*F(1, 24)
    assert np.array_equal(ypt @ s, -F(1, 48)*s)


def weight_certificate(rng):
    qf = F(2, 3)
    def coefficient(k, q):
        return max((1+(q/(1-q))**l)/l for l in range(1, k+1))/q**k
    exact = [coefficient(k, qf) for k in (1, 2, 3)]
    assert exact == [F(9, 2), F(27, 4), F(81, 8)]
    p0 = F(5, 6)
    penalty = sum(math.comb(4,k)*exact[k-1] for k in (1, 2, 3))*(1-p0)/(15*2*p0)
    # log(2)=2 atanh(1/3) > 2/3 by its positive series.
    assert penalty == F(33, 50) < F(2, 3)
    full = tuple(range(4))
    inds = [s for k in range(5) for s in combinations(full, k)]
    for j in range(32):
        q = float(qf) if j<16 else rng.uniform(.53, .85)
        w = np.repeat(1/90., 16) if j<16 else rng.dirichlet(np.ones(16))
        if j<16:
            w[0] = float(p0)
        p = dict(zip(inds, w))
        states = {i: density(2**len(i), rng) for i in inds}
        b, star, out, aligned, _ = ensembles(4, q, p, states)
        m = sum(p[i]*sum(bin(z).count("1")*v.real for z,v in enumerate(np.diag(states[i])))
                for i in inds if 0<len(i)<4)
        coeff = math.log(q/(1-q))-sum(p[i]*coefficient(len(i),q) for i in inds if 0<len(i)<4)/(2*p[()])
        assert entropy(b)-entropy(star) >= coeff*m-1e-12
        if j<16:
            assert coeff>0 and entropy(out)>=entropy(aligned)-1e-12
    return penalty


def main():
    qf, tf, mf = F(2, 3), F(1, 8), F(3, 4)
    cf = (1 - (1-qf)/qf)*(qf**3 + 2*qf**2 + qf)/8
    assert cf == F(25, 216)
    assert tf/(2/qf**2+(2*mf+tf)/cf) == F(25, 3708)
    scope_control()
    rng = np.random.default_rng(56)
    weight_penalty = weight_certificate(rng)
    count, cuts = 0, 0
    for n, repeats in [(2, 26), (3, 48), (4, 26), (5, 12)]:
        full = tuple(range(n))
        inds = [s for k in range(n+1) for s in combinations(full, k)]
        for j in range(repeats):
            q = (.5, .55, 2/3, .81, .99, 1.)[j % 6]
            w = rng.dirichlet(np.ones(len(inds)))
            if j%5 == 0:
                w[0] = 0
                w /= sum(w)
            p = dict(zip(inds, w))
            states = {i: density(2**len(i), rng) for i in inds}
            if n > 3:
                for i in inds:
                    if i != full and i:
                        satellites = sum(s < n-3 for s in i)
                        if satellites:
                            def term():
                                return tensor([density(2, rng) for _ in range(satellites)]
                                              + [density(2**(len(i)-satellites), rng)])
                            states[i] = .35*term()+.65*term()
            if j in (1, 2):
                # Exactly aligned and within 10^-5 of alignment, respectively.
                u = (j-1)*1e-5
                states = {i: (1-u)*ground(len(i))+u*v for i,v in states.items()}
            b, star, out, aligned, defect = ensembles(n, q, p, states)
            t, sigma = p[full], states[full]
            d = star[0, 0].real - np.trace(b @ sigma).real
            gap = entropy(out)-entropy(aligned)
            rhs = entropy(b)-entropy(star)+t*d+.5*t*t*(1-np.trace(sigma @ sigma).real)
            assert gap >= rhs - 2e-12
            if q > .5:
                c = (1-(1-q)/q)*min(sum(p[i]*q**(n-len(i)) for i in inds if s not in i) for s in full)
                m = sum(p[i] for i in inds if 0 < len(i) < n)
                assert gap >= t*defect/(2/q**(n-1)+(2*m+t)/c) - 2e-12
            if n > 3:
                other = sum((p[i]*placed(states[i], tuple(s-1 for s in i), n-1, q)
                             for i in inds if 0 not in i), np.zeros((2**(n-1),)*2, dtype=complex))
                background = np.kron(np.eye(2), (1-q)*other)
                y = b - background
                z = np.trace(y.reshape(2, 2**(n-1), 2, 2**(n-1)), axis1=0, axis2=2)
                assert np.linalg.eigvalsh(np.kron(np.eye(2), z)-y).min() >= -2e-12
                compressed = background + np.kron(ground(1), z)
                assert entropy(b) >= entropy(compressed)-2e-12
                source_spectrum = np.linalg.eigvalsh(b)
                reduced_spectrum = np.linalg.eigvalsh(compressed)
                for shift in (.002, .1, 1., 10.):
                    assert min(source_spectrum.min(), reduced_spectrum.min()) + shift > 0
                    before = np.log(shift+source_spectrum).sum()
                    after = np.log(shift+reduced_spectrum).sum()
                    assert before >= after-2e-11
                    cuts += 1
            count += 1
    print(json.dumps({"uniform_3_spin_coverage_exact":"25/216","stability_coefficient_exact":"25/3708",
                      "exact_NPT_control_eigenvalue":"-1/48 at every one-spin cut for six singlet pairs",
                      "ensembles_checked":count,"positive_shift_determinant_checks":cuts,
                      "unrestricted_four_spin_weight_tests":32,"exact_four_spin_log2_penalty":str(weight_penalty),
                      "sites_tested":[2,3,4,5], "entropy_unit":"nat"}, indent=2))


if __name__ == "__main__":
    main()
