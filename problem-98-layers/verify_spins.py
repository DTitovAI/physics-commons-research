"""Exact SU(2) checks for the open three-layer column and the layer-spin witness."""

from fractions import Fraction as F
from itertools import product
import json
from math import lcm
from flint import fmpz_mat


def exchange(states, first, second):
    n = len(states)
    at = {x: j for j, x in enumerate(states)}
    out = fmpz_mat(n, n)
    for col, state in enumerate(states):
        m, p = state[first], state[second]
        out[col, col] = m*p
        for step in (-1, 1):
            if abs(m + step) <= 1 and abs(p - step) <= 1:
                row = list(state)
                row[first], row[second] = m+step, p-step
                out[at[tuple(row)], col] = 1
    assert out == out.transpose()
    return out


def three_times_complement(states, i):
    # At one occupied dimer with rest spin one, the singlet has
    # amplitudes (1, -1, 1)/sqrt(3) on (-1,1), (0,0), (1,-1).
    n = len(states)
    ident = fmpz_mat(n, n)
    at = {x: j for j, x in enumerate(states)}
    for col, state in enumerate(states):
        m = state[i]
        ident[col, col] += 3
        if state[i+1] == -m:
            for p in (-1, 0, 1):
                dest = list(state)
                dest[i:i+2] = p, -p
                ident[at[tuple(dest)], col] -= 1 if (m-p) % 2 == 0 else -1
    assert ident == ident.transpose() and ident*ident == 3*ident
    return ident


def polynomial_check(matrix, strict):
    # Real symmetric M has nonnegative spectrum iff det(xI+M) has
    # nonnegative coefficients. Positive constant then excludes zero.
    assert matrix == matrix.transpose()
    coeffs = (-matrix).charpoly().coeffs()
    assert len(coeffs) == matrix.nrows()+1 and coeffs[-1] == 1
    assert all(v >= 0 for v in coeffs)
    if strict:
        assert coeffs[0] > 0
    return str(coeffs[0])


def window(mask, endpoints, charge, leakage):
    n = len(mask)
    occ = [i for i, yes in enumerate(mask) if yes]
    pos = {i: 2*j for j, i in enumerate(occ)}
    states = [x for x in product((-1, 0, 1), repeat=2*len(occ)) if sum(x) == 0]
    size = len(states)
    terms = []
    for j in range(n-1):
        if j in pos and j+1 in pos:
            terms.append((endpoints, exchange(states, pos[j], pos[j+1])))
    ident = fmpz_mat(size, size)
    for j in range(size):
        ident[j, j] = 1
    terms.append((sum(charge[j] for j in occ), ident))
    for j in occ:
        terms.append((leakage[j]/3, three_times_complement(states, pos[j])))
    den = lcm(*(f.denominator for f, mat in terms))
    mat = fmpz_mat(size, size)
    for f, op in terms:
        mat += int(f*den)*op
    determinant = polynomial_check(mat, strict=True)
    return {"occupied": "".join(map(str, mask)), "dimension": size, "scale": den,
            "determinant_digits": len(determinant)}


def raw_trimer():
    results = []
    for mask in product(range(2), repeat=3):
        occ = [j for j in range(3) if mask[j]]
        if not occ:
            continue
        states = [x for x in product((-1, 0, 1), repeat=len(occ)) if sum(x) == 0]
        n = len(states)
        E = fmpz_mat(n, n)
        for j in (0, 1):
            if mask[j] and mask[j+1]:
                E += exchange(states, occ.index(j), occ.index(j+1))
        for k in range(n):
            E[k, k] += len(occ)
        det = polynomial_check(E, strict=False)
        results.append({"occupied": "".join(map(str, mask)), "bound_saturated": det == "0"})
    assert results[-1]["bound_saturated"]
    return results


def check():
    c = F(8849, 796475)
    h = F(9, 100)
    # The first two-site allocation is included as a control. The three-site
    # allocation charges primarily the middle layer and improves the threshold.
    pair_charge = [F(31, 1000)]*2
    pair_leak = [F(45, 4)]*2
    charge = [F(3, 500), F(6, 125), F(3, 500)]
    leak = [F(3, 10), F(57, 5), F(3, 10)]
    report = {}
    for name, a, b in (("pair", pair_charge, pair_leak), ("triple", charge, leak)):
        n = len(a)
        rows = [window(mask, F(1, n-1), a, b) for mask in product(range(2), repeat=n) if any(mask)]
        threshold = (c/h - sum(a)) / sum(b)
        report[name] = dict(blocks=rows, charge=str(sum(a)), leakage=str(sum(b)),
                            minimum_fraction=str(threshold))
    r = F(report["triple"]["minimum_fraction"])
    assert r == F(909607, 172038600) and r > F(1, 190) and r > F(report["pair"]["minimum_fraction"])
    report["open_column"] = raw_trimer()
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(check(), indent=2))
