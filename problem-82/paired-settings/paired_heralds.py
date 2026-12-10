"""Try two opposite heralds for each distant analyzer and certify feasible LPs."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import lcm
from pathlib import Path
import time

import numpy as np
from scipy import sparse
from scipy.linalg import qr
from scipy.optimize import linprog

from certificate import norm, scaled, quantum
from search import form_for_strings, local_test

HERE = Path(__file__).resolve().parent
ZERO = (F(0), F(0))
ONE = (F(1), F(0))
ETA = F(33, 50)


def layout(h, case):
    if case == "xy":
        left = right = [ONE, (F(0), F(1))]
    elif case == "real":
        left = [ONE, (F(2, 5), F(0))]
        right = [(F(-2, 3), F(0)), ONE]
    else:
        left = [(F(3, 4), F(1, 4)), (F(-1, 2), F(5, 4))]
        right = [(F(2, 3), F(-1, 3)), (F(1, 5), F(1))]

    def settings(macro, remote, sign):
        measurements = [ZERO, (sign*h, F(0))]
        for w in remote:
            conjugate = (w[0], -w[1])
            measurements.extend([scaled(h*h, conjugate), scaled(-h*h/norm(w), conjugate)])
        return measurements+macro
    return settings(left, right, 1), settings(right, left, -1)


def target_tables(h, az, bz, eta=ETA):
    pairs = [[quantum(h*h, z, w, eta) for w in bz] for z in az]
    singles = [sum(pairs[x][0][a]) for x in range(len(az)) for a in (0, 2)]
    moments = [F(1), *singles]
    for y in range(len(bz)):
        for b in (0, 2):
            moments.append(sum(row[b] for row in pairs[0][y]))
            moments.extend(pairs[x][y][a][b] for x in range(len(az)) for a in (0, 2))
    return pairs, moments


def simplex_strings(strings, primal, n):
    count = len(strings)
    coordinates = primal.reshape(1+2*n, count)
    result = {}
    for i in np.flatnonzero(coordinates[0] > 1.e-15):
        mass = coordinates[0, i]
        plus = np.clip(coordinates[1::2, i], 0, mass)
        through_minus = np.maximum(plus, np.clip(mass-coordinates[2::2, i], 0, mass))
        endpoints = sorted([0., mass, *plus, *through_minus])
        alice = tuple(map(int, strings[i]))
        for lo, hi in zip(endpoints, endpoints[1:]):
            if hi-lo <= 1.e-15:
                continue
            point = (lo+hi)/2
            bob = tuple(int(x) for x in ((point >= plus).astype(int)+(point >= through_minus)))
            result[alice, bob] = result.get((alice, bob), 0.) + hi-lo
    return list(result)


def features(answers):
    return [1]+[int(o == k) for o in answers for k in (0, 2)]


def integer_solve(matrix, target):
    # Fraction-free elimination keeps the coefficient matrix integral.
    size = len(matrix)
    den = lcm(*(v.denominator for v in target))
    a = [list(map(int, row))+[int(v*den)] for row, v in zip(matrix, target)]
    previous = 1
    for k in range(size-1):
        pivot_index = next(i for i in range(k, size) if a[i][k])
        a[k], a[pivot_index] = a[pivot_index], a[k]
        pivot = a[k][k]
        for i in range(k+1, size):
            factor = a[i][k]
            for j in range(k+1, size+1):
                a[i][j] = (pivot*a[i][j]-factor*a[k][j])//previous
            a[i][k] = 0
        previous = pivot
    weights = [F(0)]*size
    for i in reversed(range(size)):
        rhs = F(a[i][-1], den)-sum(a[i][j]*weights[j] for j in range(i+1, size))
        weights[i] = rhs/a[i][i]
    return weights


def certify(strategies, pairs, moments):
    m, n = len(pairs), len(pairs[0])
    zeros = [(x,y,a,b) for x,y,a,b in product(range(m),range(n),range(3),range(3))
             if pairs[x][y][a][b] == 0]
    score = (pairs[0][0][0][0]+pairs[0][1][0][0]+pairs[1][0][0][0]-pairs[1][1][0][0]
             -sum(pairs[0][0][0])-sum(row[0] for row in pairs[0][0]))
    def compatible(a,b):
        if any(a[x] == i and b[y] == j for x,y,i,j in zeros):
            return False
        if score == 0:
            tested = b[0] if (a[0] == 0) == (a[1] == 0) else b[1]
            return (tested == 0) == (a[0] == 0)
        return True
    strategies = [(a,b) for a,b in strategies if compatible(a,b)]
    if not strategies:
        raise ValueError("no compatible strategies")
    # At a cell with tiny positive probability the physical mixing weights can be
    # tiny as well. Scale each unknown by its smallest occupied cell probability,
    # and make every nonzero constraint have right side one.
    evidence = np.asarray(pairs,dtype=float).ravel()
    indices = np.asarray([[(x*n+y)*9+a[x]*3+b[y] for x,y in product(range(m),range(n))]
                          for a,b in strategies])
    active = evidence[indices]
    assert np.min(active)>0
    capacity = active.min(axis=1)
    entries = sparse.coo_matrix(((capacity[:,None]/active).ravel(),
                    (indices.ravel(),np.repeat(np.arange(len(strategies)),m*n))),
                    shape=(m*n*9,len(strategies))).tocsr()[evidence>0]
    compressed = linprog(np.zeros(len(strategies)),A_eq=entries,
                         b_eq=np.ones(entries.shape[0]), method="highs",
                         options={"primal_feasibility_tolerance":1.e-9,
                                  "dual_feasibility_tolerance":1.e-9})
    if not compressed.success:
        raise ValueError("restricted deterministic support insufficient")
    support = np.flatnonzero(compressed.x > 1.e-12)
    strategies = [strategies[i] for i in support]
    columns = [np.outer(features(b), features(a)).ravel() for a,b in strategies]
    mat = np.asarray(columns, dtype=np.int8).T
    _, r, perm = qr(mat.T.astype(float), pivoting=True, mode="economic")
    size = mat.shape[1]
    assert size <= len(moments) and np.min(abs(np.diag(r))) > 1.e-9
    selected = perm[:size]
    weights = integer_solve(mat[selected], [moments[i] for i in selected])
    assert min(weights) >= 0 and sum(weights) == 1
    replay = [[[[F(0) for b in range(3)] for a in range(3)] for y in range(n)] for x in range(m)]
    records = []
    for (a, b), w in zip(strategies, weights):
        if w:
            records.append(["".join(map(str, a)), "".join(map(str, b)), str(w)])
            for x, y in product(range(m), range(n)):
                replay[x][y][a[x]][b[y]] += w
    assert replay == pairs
    return records


def run(h, case, alice_count, exact, save, efficiency="target"):
    eta = (2*(1+h*h)/(3+h*h) if efficiency == "ch" else
           ETA if efficiency == "target" else F(efficiency))
    az, bz = layout(h, case)
    # Confirm both perfect conditional outcomes per distant regular analyzer.
    full, _ = target_tables(h, az, bz)
    for k in range(2):
        assert full[2+2*k][6+k][0][1] == full[3+2*k][6+k][0][0] == 0
        assert full[6+k][2+2*k][1][0] == full[6+k][3+2*k][0][0] == 0
    if alice_count < 8:
        keep = {5:[0,1,2,3,6], 6:[0,1,2,3,6,7], 7:[0,1,2,3,4,6,7]}
        az = [az[i] for i in keep[alice_count]]
    m, n = len(az),len(bz)
    pairs, moments = target_tables(h, az, bz, eta)
    target = np.asarray(list(map(float, moments)))
    scale = 1/np.maximum(abs(target), 1.e-6)
    pattern = np.asarray(list(product(range(3),repeat=m)), dtype=np.int8)
    rng = np.random.default_rng(4102+m)
    keep_random = rng.random(len(pattern))
    singular = pattern[:, :m-(1 if m==5 else 2)]
    necessary = ((singular == 0).sum(axis=1) == 0) | ((singular == 1).sum(axis=1) == 0)
    result = {"case":case, "q":str(h*h), "h":str(h), "eta":str(eta), "settings":[m, n]}
    tic = time.monotonic()
    for fraction in [.055, .19, 1.]:
        strings = pattern[necessary | (keep_random < fraction)]
        eq, ub = form_for_strings(strings, n)
        sol = linprog(np.zeros(eq.shape[1]), A_eq=eq.multiply(scale[:,None]), b_eq=target*scale,
                      A_ub=ub, b_ub=np.zeros(ub.shape[0]), method="highs",
                      options={"primal_feasibility_tolerance":1.e-9,
                               "dual_feasibility_tolerance":1.e-9, "time_limit":180})
        if sol.success:
            result.update(outcome="feasible_numerical", alice_strings_tried=len(strings))
            if exact:
                try:
                    records = certify(simplex_strings(strings, sol.x, n), pairs, moments)
                except (AssertionError, StopIteration, ValueError, ZeroDivisionError):
                    from face_solver import exact_on_face
                    records = exact_on_face(pairs,moments)
                    if records is None:
                        result["outcome"] = "feasible_numerical_only"
                        break
                result.update(outcome="exact_local", rational_strategies=len(records),
                              exact_cells=m*n*9)
                if save:
                    label = "" if efficiency == "target" else "-"+str(eta).replace("/", "_")
                    path = HERE/f"model-{case}-{h.denominator}-{m}x{n}{label}.json"
                    path.write_text(json.dumps({**result,"weights":records},indent=2)+"\n")
            break
    else:
        numeric = lambda zg: np.asarray([complex(float(x),float(y)) for x,y in zg])
        result.update(local_test(float(h*h), numeric(az), numeric(bz), float(eta), diagnostic=True))
    result["seconds"] = round(time.monotonic()-tic,2)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("size", type=int, choices=[5,6,7,8])
    parser.add_argument("--den", nargs="+", type=int, default=[8,4])
    parser.add_argument("--cases", nargs="+", choices=["xy","real","complex"],
                        default=["xy","real","complex"])
    parser.add_argument("--exact", action="store_true")
    parser.add_argument("--save", action="store_true")
    parser.add_argument("--efficiency", default="target",
                        help="target, ch for the exact two-setting threshold, or a rational number")
    args = parser.parse_args()
    for denominator, case in product(args.den, args.cases):
        print(json.dumps(run(F(1,denominator),case,args.size,args.exact,args.save,args.efficiency)),
              flush=True)
