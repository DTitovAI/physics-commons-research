"""Construct independent exact SOS certificates from the official polynomial target.

Usage: python certify.py PATH_TO_OFFICIAL_sos_target.py OUTPUT_DIRECTORY
Requires NumPy and CVXOPT. The official checker is run separately.
"""

import importlib.util
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np
from cvxopt import matrix, solvers


def solve_case(target, name, margin):
    poly, basis = target(name, margin)
    n = len(basis)
    positions = [(i, j) for i in range(n) for j in range(i, n)]
    groups = defaultdict(list)
    for k, (i, j) in enumerate(positions):
        exponent = tuple(x + y for x, y in zip(basis[i], basis[j]))
        groups[exponent].append((k, 1 if i == j else 2))
    keys = sorted(groups)
    m = len(positions)
    A = np.zeros((len(keys), m + 1))
    for row, ex in enumerate(keys):
        for k, weight in groups[ex]:
            A[row, k] = weight
    G = np.zeros((n*n, m+1))
    for k, (i, j) in enumerate(positions):
        G[i+j*n,k] = G[j+i*n,k] = -1
    G[::n+1,-1] = 1
    objective = np.zeros(m+1)
    objective[-1] = -1
    result = solvers.sdp(matrix(objective), Gs=[matrix(G)], hs=[matrix(0.,(n,n))],
                         A=matrix(A), b=matrix([float(poly.get(ex,0)) for ex in keys]))
    if result.get("x") is None:
        raise RuntimeError(f"No numerical Gram matrix for {name}")
    raw = list(result["x"])[:-1]
    for denominator in (16, 64, 256, 1024, 10000, 1000000):
        entries = [Fraction(x).limit_denominator(denominator) if name == "A4"
                   else Fraction(round(x*denominator),denominator) for x in raw]
        for ex in keys:
            group = groups[ex]
            error = poly.get(ex,0) - sum(w*entries[k] for k,w in group)
            k,w = group[0]
            entries[k] += error / Fraction(w)
        q = [[Fraction() for _ in range(n)] for _ in range(n)]
        for v,(i,j) in zip(entries,positions):
            q[i][j] = q[j][i] = v
        if psd(q):
            return {"case":name,"margin":str(margin),"gram":[[str(v) for v in row] for row in q]}
    raise RuntimeError(f"Rational PSD reconstruction failed for {name}, minimum-eigenvalue target {result['x'][-1]:.4g}")


def psd(mat):
    q = [row[:] for row in mat]
    while q:
        pivot = q[0][0]
        if pivot < 0 or (not pivot and any(q[0])):
            return False
        if pivot:
            q = [[q[i][j]-q[0][i]*q[0][j]/pivot for j in range(1,len(q))]
                 for i in range(1,len(q))]
        else:
            q = [row[1:] for row in q[1:]]
    return True


def main():
    spec = importlib.util.spec_from_file_location("official_target",sys.argv[1])
    official = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(official)
    solvers.options.update({"show_progress":False, "maxiters":150})
    margins = dict(A4=Fraction(3,2),C5=Fraction(6),**{"D5+":Fraction(5),"D5-":Fraction(7),
                                                "F20_0":Fraction(6),"F20_2":Fraction(4)})
    proofs = [solve_case(official.target,name,m) for name,m in margins.items()]
    dest = Path(sys.argv[2])
    dest.mkdir(exist_ok=True, parents=True)
    (dest/"proof.json").write_text(json.dumps({"proofs":proofs},indent=1)+"\n")
    print("Independently constructed:", ", ".join(f"{p['case']}={p['margin']}" for p in proofs))


if __name__=="__main__":
    main()
