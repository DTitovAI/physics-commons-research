"""Construct a rational polarization seed near a numerical SDP optimum."""

import argparse
from itertools import combinations
import json

import cvxpy as cp
import numpy as np


def optimized_seed(cells, permittivity, perturbation, denominator):
    phase = (63 + 16j) / 65
    scale = 4 / 65
    operator = np.diag(np.full(cells, 2 - scale * (1 + 0.05j), complex))
    operator[0, 0] -= phase
    operator[-1, -1] -= phase
    off_diagonal = -np.ones(cells - 1)
    operator += np.diag(off_diagonal, 1) + np.diag(off_diagonal, -1)
    source = np.zeros(cells, complex)
    source[0] = phase.conjugate() - phase
    green = scale * np.linalg.inv(operator)
    incident = np.linalg.solve(operator, source)
    fields = np.column_stack([green, incident])
    selector = np.column_stack([np.eye(cells, dtype=complex), np.zeros(cells)])
    reflection = fields[0].copy()
    reflection[-1] -= 1
    covariance = cp.Variable((cells + 1, cells + 1), hermitian=True)
    residual = selector - (permittivity - 1) * fields
    constraints = [covariance >> 0, covariance[-1, -1] == 1,
                   cp.diag(selector @ covariance @ residual.conj().T) == 0]
    program = cp.Problem(cp.Maximize(cp.real(reflection @ covariance @ reflection.conj())), constraints)
    try:
        program.solve(solver="CLARABEL", tol_gap_abs=2e-9, tol_feas=5e-9,
                      tol_gap_rel=2e-9, max_iter=180)
    except cp.error.SolverError:
        program.solve(solver="SCS", eps=3e-7, max_iters=16000)
    if covariance.value is None:
        raise RuntimeError(program.status)
    spectrum, vectors = np.linalg.eigh(covariance.value[:cells, :cells])
    main = vectors[:, -2:] * np.sqrt(spectrum[-2:])
    for column in main.T:
        pivot = column[np.argmax(abs(column))]
        column *= pivot.conjugate() / abs(pivot)
    pivots = max(combinations(range(cells), 2),
                 key=lambda rows: abs(np.linalg.det(main[list(rows)])))
    factor = np.zeros((cells, cells), complex)
    factor[:, :2] = main
    for k, row in enumerate(j for j in range(cells) if j not in pivots):
        factor[row, k + 2] = perturbation
    integer = np.stack([np.rint(factor.real * denominator).astype(int),
                        np.rint(factor.imag * denominator).astype(int)], axis=2)
    return {"denominator": denominator, "factor": integer.tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", default=7, type=int)
    parser.add_argument("--permittivity", default=5.17945, type=float)
    parser.add_argument("--perturbation", default=0.006, type=float)
    parser.add_argument("--denominator", default=1000000, type=int)
    args = parser.parse_args()
    print(json.dumps(optimized_seed(args.cells, args.permittivity, args.perturbation, args.denominator)))
