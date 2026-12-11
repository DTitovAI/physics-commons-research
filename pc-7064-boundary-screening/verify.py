"""Exact transfer/commutator checks and independent small-Hilbert-space tests."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from random import Random

import numpy as np


def matmul(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)] for row in left]


def three_labels():
    return [[F(1, 3) + F(u * v, 60) for v in (1, 1, -2)] for u in (1, -1, 0)]


def conditional(T, left, right):
    weights = [T[left][b] * T[b][right] for b in range(len(T))]
    return [w / sum(weights) for w in weights]


def two_site_term(T):
    # Build columns of the virtual-to-physical map, with exterior labels free.
    q = len(T)
    columns = np.zeros((q**4, q**2))
    for a, b, c in product(range(q), repeat=3):
        index = np.ravel_multi_index((a, b, b, c), (q, q, q, q))
        columns[index, q*a+c] = np.sqrt(float(T[a][b] * T[b][c]))
    basis, _ = np.linalg.qr(columns, mode="reduced")
    return np.eye(q**4) - basis @ basis.T


def finite_gap(T, analytical_lower):
    q = len(T)
    term = two_site_term(T)
    left = np.kron(term, np.eye(q*q))
    right = np.kron(np.eye(q*q), term)
    H = left + right
    # The two unused exterior labels separate exact independent sectors.
    eigenvalues = []
    for a, b in product(range(q), repeat=2):
        ids = [np.ravel_multi_index((a, *x, b), (q,)*6)
               for x in product(range(q), repeat=4)]
        eigenvalues.extend(np.linalg.eigvalsh(H[np.ix_(ids, ids)]))
    positive = [v for v in eigenvalues if v > 1e-9]
    assert len(eigenvalues) - len(positive) == q*q
    assert min(eigenvalues) > -1e-11 and min(positive) > analytical_lower - 1e-11
    comm = np.linalg.norm(left @ right - right @ left)
    assert comm > .01
    return {"dimension":q**6, "kernel":q*q, "positive_gap_numeric":round(float(min(positive)),10)}


def boundary_channel(T, collar, inner):
    # Direct partial trace by grouping path amplitudes on matching exterior physical labels.
    q = len(T)
    L = 2*collar + inner
    inside_size = q**(inner+1)
    gram = defaultdict(lambda: np.zeros(inside_size))
    for labels in product(range(q), repeat=L+1):
        w = F(1)
        for a,b in zip(labels,labels[1:]):
            w *= T[a][b]
        outside = (labels[:collar+1], labels[collar+inner:])
        index = np.ravel_multi_index(labels[collar:collar+inner+1], (q,)*(inner+1))
        gram[outside][index] += np.sqrt(float(w))
    reductions = defaultdict(lambda: np.zeros((inside_size, inside_size)))
    for (lhs,rhs), vec in gram.items():
        reductions[lhs[0], rhs[-1]] += np.outer(vec, vec)
    matrices = [m/m.trace() for m in reductions.values()]
    max_norm = max(np.linalg.norm(m-matrices[0], ord="nuc") for m in matrices)
    return float(max_norm)


def four_leg_checks():
    u, v = (1,-1,0), (1,1,-2)
    weights = np.array([96+u[a]*v[b]*u[c]*v[d] for a,b,c,d in product(range(3), repeat=4)],
                       dtype=np.int64).reshape((3,)*4)
    assert all(sum(xs)==0 for xs in (u,v,tuple(x*y for x,y in zip(u,v))))
    assert (weights.min(),weights.max()) == (92,100)
    plaquette = np.einsum("axby,xcdz,ewyf,wgzh->abcdefgh",
                          weights,weights,weights,weights,optimize=True)
    assert np.all(plaquette == 3**4 * 96**4)
    e = F(1,96)
    joint = [[(1+e*v[b])*(1+e*u[b]*u[c])*(1+e*v[c]) for c in range(3)] for b in range(3)]
    b_zero = [joint[0][c]/sum(row[c] for row in joint) for c in range(3)]
    diff = b_zero[0] - sum(x*y for x,y in zip(joint[0],b_zero))/sum(joint[0])
    assert diff == (1+e)*e/3*(1-2*e*(1+e)/3) and diff>0
    assert 1-12*4*e == F(1,2)
    # A ring surrounding the central site. Sum its eight bond labels using a trace
    # of 3 x 3 matrices, separately for each assignment of inner and outer legs.
    ring = [(0,0),(1,0),(2,0),(2,1),(2,2),(1,2),(0,2),(0,1)]
    directions = [(-1,0),(1,0),(0,-1),(0,1)]
    rng = Random(7064)
    samples = 80
    for _ in range(samples):
        result = [[int(i==j) for j in range(3)] for i in range(3)]
        for j,(x,y) in enumerate(ring):
            prev,nxt = ring[j-1],ring[(j+1)%len(ring)]
            before = directions.index((prev[0]-x,prev[1]-y))
            after = directions.index((nxt[0]-x,nxt[1]-y))
            sides = [rng.randrange(3) for _ in range(4)]
            local = [[0]*3 for _ in range(3)]
            for a,b in product(range(3),repeat=2):
                sides[before],sides[after] = a,b
                local[a][b] = int(weights[tuple(sides)])
            result = matmul(result,local)
        assert sum(result[i][i] for i in range(3)) == (3*96)**8
    return {"exact_plaquette_assignments":int(plaquette.size),
            "exact_annulus_assignments":samples,"exact_perpendicular_commutator_entry":str(diff),
            "coupled_uniform_gap_bound":"1/2"}


def main():
    T = three_labels()
    assert all(sum(row) == 1 and min(row) > 0 for row in T)
    assert T[0] != T[1] and matmul(T,T) == [[F(1,3)]*3 for _ in range(3)]
    p = conditional(T,0,0)
    comm = p[0] - sum(p[c]*conditional(T,0,c)[0] for c in range(3))
    assert comm == F(63,4000)
    lo = min(map(min,T))
    hi = max(map(max,T))
    gap_bound = 1 - 4*(hi-lo)/(hi+lo)
    assert gap_bound == F(3,5)
    screenings = [boundary_channel(T,2,k) for k in (1,2)]
    assert max(screenings) < 5e-13
    assert boundary_channel(T,1,1) > 1e-3
    t = F(1,5)
    S = [[(1+t)/2,(1-t)/2],[(1-t)/2,(1+t)/2]]
    power = [[F(1),F(0)],[F(0),F(1)]]
    for ell in range(1,13):
        power = matmul(power,S)
        assert power[0][0]-power[1][0] == t**ell
    # Inner diamond of 2001 rows, collar two. Square the affinity test (no radicals).
    assert (1-t**4)**2001 < F(1,16)
    output = {**four_leg_checks(),
        "exact_reset_index":2, "exact_commutator_entry":str(comm),
        "positive_example_global_gap_lower_bound":str(gap_bound),
        "binary_example_global_gap_lower_bound":str(1-4*t),
        "finite_three_site_spectra":[finite_gap(T,float(gap_bound)),finite_gap(S,float(1-4*t))],
        "direct_partial_trace_inner_lengths_at_collar_two":[1,2],
        "largest_numeric_trace_norm_residual":float("%.2g" % max(screenings)),
        "binary_boundary_powers_checked":12,
        "binary_two_step_collar_2001_rows_trace_norm_strictly_above":"3/2"
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
