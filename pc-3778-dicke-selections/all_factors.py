"""Constructively decide whether every range-r annihilator factorizes at range k."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
import sympy as s
from factors import solve_factors, word_basis
from verify import prescribed_probability


def hermitian_basis(size):
    eye = s.eye(size)
    for a in range(size):
        yield eye[:, a]*eye[a, :]
        for b in range(a+1, size):
            block = eye[:, a]*eye[b, :]
            yield block+block.T
            yield s.I*(block-block.T)


def all_annihilators_factor(n, d, selection, r, k):
    """Return (True, [], 0) or (False, local counterexample, exact squared residual)."""
    if not (d >= 1 and 1 <= r <= n and 1 <= k <= n):
        raise ValueError("invalid chain dimensions or ranges")
    if any(len(m) != d or min(m) < 0 or sum(m) != n for m in selection):
        raise ValueError("invalid occupation")
    source = [(j, r, s.ImmutableMatrix(a)) for j in range(n) for a in hermitian_basis(d**r)]
    blocks = [tuple((j+h) % n for h in range(r)) for j, _, _ in source]

    @lru_cache(maxsize=None)
    def density(size):
        words = word_basis(d, size)
        compositions = [tuple(w.count(a) for a in range(d)) for w in words]
        weights = {c: sum(prescribed_probability(m, w) for m in selection)
                   for c, w in zip(compositions, words)}
        return s.Matrix(len(words), len(words), lambda i,j:
                        weights[compositions[i]] if compositions[i]==compositions[j] else 0)

    @lru_cache(maxsize=None)
    def embed(a, positions, size):
        words = word_basis(d, size)
        free = [j for j in range(size) if j not in positions]
        indices = {w: j for j, w in enumerate(product(range(d), repeat=len(positions)))}
        local = [indices[tuple(w[j] for j in positions)] for w in words]
        outside = [tuple(w[j] for j in free) for w in words]
        return s.SparseMatrix(len(words), len(words), lambda i,j:
                              a[local[i],local[j]] if outside[i]==outside[j] else 0)

    def element(i, j):
        union = sorted(set(blocks[i]) | set(blocks[j]))
        def lift(idx):
            return embed(source[idx][2],tuple(union.index(v) for v in blocks[idx]),len(union))
        pair = lift(i)*lift(j)
        rho = density(len(union))
        return s.re(sum(rho[col,row]*v for (row,col),v in pair.todok().items()))

    gram = s.zeros(len(source))
    for i in range(len(source)):
        for j in range(i, len(source)):
            gram[i,j] = gram[j,i] = element(i,j)
    for coefficients in gram.nullspace():
        terms = defaultdict(lambda: s.zeros(d**r))
        for (j, _, a), coeff in zip(source,coefficients):
            if coeff:
                terms[j] += coeff*a
        remainder = [(j,r,a) for j,a in terms.items() if a != s.zeros(d**r)]
        residual, _ = solve_factors(n,d,selection,k,remainder)
        if residual:
            return False, remainder, residual
    return True, [], 0
