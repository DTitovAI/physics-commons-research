"""Exact finite-volume certificates built from symmetry-matched conditional spin exchanges."""
import argparse
import hashlib
import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, lcm
from pathlib import Path
import sys
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
ROOT = Path(__file__).resolve().parent
sys.path[:0] = [str(ROOT.parent / 'problem-98-continuation'), str(ROOT.parent / 'problem-98-mixed')]
from certificate import add, dot, group, make, quantize, transform
from compact_gram import verify_block
from fusion import DIMER_U, LocalPencil
from mixed_cells import endpoints
from quadratic import enable, expanded_atoms
from verify_mixed import blocked_gram, check_periodic_support, spin_flip_blocks
from scipy.sparse.csgraph import reverse_cuthill_mckee

def load_json(path):
    return json.loads(path.read_text())

def physical_record(parent, target):
    """Rescale just the planar bonds, quantize, and restore their exact orbit total."""
    g = F(parent['rational_certificate']['g'])
    if target == g:
        return parent
    original = quantize(parent, g)
    planar = [i for i, name in enumerate(parent['operators']) if name[0] == 'p']
    den = lcm(parent['rational_certificate']['denominator'], target.denominator, 100000000)
    ints = [round(w * (target / g if i in planar else 1) * den) for i, w in enumerate(original)]
    assert all((ints[i] == original[i] * den for i in range(len(ints)) if i not in planar))
    ints[max(planar, key=lambda i: abs(ints[i]))] += int(2 * target * den) - sum((ints[i] for i in planar))
    return dict(points=parent['points'], extra=parent['extra'], operators=parent['operators'], rational_certificate=dict(g=str(target), denominator=den, numerators=ints))

def local_base(record, groups):
    """Construct both-spin physical interactions in the declared dimer basis."""
    polynomial = {}
    weights = quantize(record, F(record['rational_certificate']['g']))
    for weight, part in zip(weights, expanded_atoms(record['points'], record['extra'], record['operators'])):
        for word, value in part.items():
            add(polynomial, word, weight * value)
    return LocalPencil(polynomial, {}, declared_groups=groups)

def bit_indices(mask, length):
    return [i for i in range(length) if mask & 1 << i]

def normalized_image(marked, left, right, symmetry):
    """Canonicalize one transformed observable modulo even translations."""
    chunks = [left, right, *marked] if left else list(marked)
    transformed = [tuple(sorted((transform(site, symmetry) for site in block))) for block in chunks]
    origin = tuple((x - x % 2 for x in min((site for chunk in transformed for site in chunk))))
    blocks = [tuple((tuple((x - y for x, y in zip(site, origin))) for site in block)) for block in transformed]
    if left:
        return (tuple(sorted(blocks[:2])), tuple(sorted(blocks[2:])))
    return ((), tuple(sorted(blocks)))

def occupations(groups, f, bonds, terms, den):
    """Prove cancellation of each signed pair and tabulate its local coefficient."""
    assert den > 0
    site_set = {s for g in groups for s in g}
    full = {tuple(sorted(g)) for g in groups[:f]}
    for left, right in bonds:
        assert set(left).isdisjoint(right) and set(left + right) <= site_set
        assert all((len(end) == 1 or tuple(sorted(end)) in full for end in (left, right)))
    result = np.zeros((1 + len(bonds), 1 << f), dtype=np.int64)
    pattern = np.arange(1 << f)

    @lru_cache(maxsize=None)
    def orbit(edge, mask):
        assert 0 <= edge <= len(bonds) and 0 <= mask < 1 << f
        left, right = bonds[edge - 1] if edge else ((), ())
        marked = [groups[i] for i in bit_indices(mask, f)]
        assert left or marked
        if left and tuple(sorted(left)) not in full and (tuple(sorted(right)) not in full):
            # A spectator triplet projector annihilates the complete singlet core
            # when neither end of the exchange is a complete dimer spin.
            assert marked
        assert all((set(block).isdisjoint(left + right) for block in marked))
        return min((normalized_image(marked, left, right, sym) for sym in group()))
    assert sum((abs(row[0]) for row in terms)) < 2 ** 52
    for value, e1, m1, e2, m2 in terms:
        assert isinstance(value, int) and orbit(e1, m1) == orbit(e2, m2)
        result[e1, pattern & m1 == m1] += value
        result[e2, pattern & m2 == m2] -= value
    return result

def square_weights(groups, f, masks):
    """Identify every marked face geometrically and count it once per cell."""
    if not masks:
        return {}
    weights = Counter()
    for mask in masks:
        assert 0 < mask < 1 << f
        dimers = [groups[i] for i in bit_indices(mask, f)]
        assert len(dimers) == 4
        for symmetry in group():
            anchor = [tuple((min(c) for c in zip(*(transform(p, symmetry) for p in d)))) for d in dimers]
            centers = [((x - y) // 2, (x + y) // 2, z) for x, y, z in anchor]
            assert all(((x - y) % 2 == 0 for x, y, z in anchor))
            u, v, z = (min(c) for c in zip(*centers))
            assert set(centers) == {(u + i, v + j, z) for i, j in product(range(2), repeat=2)}
            # Each elementary dimer square is centered at an empty physical plaquette.
            empty = (u + v + 1, v - u, z)
            weights[tuple((i % 2 for i in empty))] += F(4, len(group()) * len(masks))
    assert weights == {(x, 1 - x, z): F(1) for x, z in product(range(2), repeat=2)}
    return {str(k): str(v) for k, v in sorted(weights.items())}

def dimer_weights(groups, f):
    """Check the coefficient of a uniform triplet field after lattice averaging."""
    counts = Counter()
    for dimer in groups[:f]:
        for symmetry in group():
            anchor = tuple((min(c) % 2 for c in zip(*(transform(p, symmetry) for p in dimer))))
            counts[anchor] += F(4, len(group()) * f)
    assert counts == {(x, x, z): F(1) for x, z in product(range(2), repeat=2)}

def dot_numerator(groups, bond):
    """4 times a dot product in unnormalized dimer columns, built using physical swaps."""
    left, right = bond
    ids = tuple((i for i, g in enumerate(groups) if set(g).intersection(left + right)))
    sites = tuple((p for i in ids for p in groups[i]))
    L = len(sites)
    states = np.arange(1 << L)
    m = np.zeros((len(states), len(states)), dtype=np.int64)
    for p, q in product(left, right):
        i = L - 1 - sites.index(p)
        j = L - 1 - sites.index(q)
        flip = (states >> i ^ states >> j) & 1
        m[states ^ (flip << i | flip << j), states] += 2
        m[states, states] -= 1
    basis = np.array([[1]], dtype=np.int64)
    for i in ids:
        basis = np.kron(basis, DIMER_U if len(groups[i]) == 2 else np.eye(2, dtype=np.int64))
    return (ids, basis.T @ m @ basis)

def audit_entries(state, local, old, common, old_den, K, coefficients, grid, extra, square_den, tables):
    # A second matrix implementation computes each exchange from physical spin permutations.
    rng = np.random.default_rng(23631 + len(state))
    n = len(state)
    f = K.f
    tested = 0
    for _ in range(min(18, n)):
        i = int(rng.integers(n))
        ix = local.indices[local.indptr[i]:local.indptr[i + 1]]
        for j in (i, int(rng.choice(ix)) if len(ix) else i, int(rng.integers(n))):
            a, b = (int(state[k]) for k in (i, j))
            u = [a >> o & d - 1 for o, d in zip(K.offset, K.radii)]
            v = [b >> o & d - 1 for o, d in zip(K.offset, K.radii)]
            p = sum((1 << k for k in range(f) if v[k] != 0))
            zr = sum((s in (0, 2) for s in u[:f]))
            zc = sum((s in (0, 2) for s in v[:f]))
            total = 0
            for edge, (ids, matrix) in enumerate(tables, 1):
                w = int(coefficients[edge, p])
                if not w or any((u[k] != v[k] for k in range(len(u)) if k not in ids)):
                    continue
                ir = ic = 0
                for k in ids:
                    ir = ir * K.radii[k] + u[k]
                    ic = ic * K.radii[k] + v[k]
                rest = sum((u[k] in (0, 2) for k in range(f) if k not in ids))
                total += w * int(matrix[ir, ic]) * (1 << rest)
            correction = F(total, 4 * grid * (1 << zr // 2 + zc // 2))
            if i == j:
                correction += (1 + zc % 2) * (F(int(coefficients[0, p]), grid) + F(int(extra[p]), square_den))
            assert F(int(local[i, j]), common) == F(int(old[i, j]), old_den) + correction
            tested += 1
    return tested

def verify(spec, parent, full, sector_observer=None, hybrid=False):
    """Verify the physical identity and, when requested, every positivity block."""
    g = F(spec['coupling'])
    record = physical_record(parent, g)
    G = tuple((tuple((tuple(p) for p in grp)) for grp in spec['groups']))
    f = len(record['points'])
    assert set(G[:f]) == {tuple(sorted(endpoints(p))) for p in record['points']}
    assert set(G[f:]) == {(tuple(p),) for p in record['extra']}
    all_sites = [p for grp in G for p in grp]
    assert len(set(all_sites)) == len(all_sites)
    bonds = tuple((tuple((tuple((tuple(p) for p in end)) for end in edge)) for edge in spec['bonds']))
    terms = spec['terms']
    grid = spec['denominator']
    table = occupations(G, f, bonds, terms, grid)
    a, b, delta = map(F, (spec['per_dimer_lift'], spec['per_square_penalty'], spec['constant_lift']))
    assert delta >= 0
    masks = spec['square_masks']
    squares = square_weights(G, f, masks)
    dimer_weights(G, f)
    assert masks or b == 0
    # The average translated constant per spin is 1/2, and dimer/square totals are each exact.
    common_add = lcm(a.denominator, delta.denominator, b.denominator * max(1, len(masks)))
    extra = np.array([int(common_add * (delta + a * pat.bit_count() + b * F(sum((pat & m == m for m in masks)), max(1, len(masks))))) for pat in range(1 << f)], dtype=np.int64)
    h = F(spec.get('interlayer', '9/100'))
    if h == F(9, 100):
        dimensions = check_periodic_support(make(record, g))
    else:
        from layer_identity import verify_simple_parent
        dimensions = verify_simple_parent(record, g, h)
    for sym in group():
        img = [transform(site, sym) for site in all_sites]
        span = [max(v) - min(v) for v in zip(*img)]
        for per in product(*(range(4, max(6, 2 * (x // 2 + 1) + 1), 2) for x in span)):
            assert len({tuple((x % p for x, p in zip(s, per))) for s in img}) == len(img)
    K = local_base(record, G)
    edges = [LocalPencil(dot(left, right), {}, declared_groups=G) for left, right in bonds]
    for e in edges:
        assert set(e.active) <= set(K.active)
        e.active = K.active
        e.passive = K.passive
    common = lcm(K.den[0], grid, common_add, *(e.den[0] * grid for e in edges))
    assert common < 1 << 55
    diagonal_bound = (int(abs(table[0]).max(initial=0)) * (common // grid)
                      + int(abs(extra).max(initial=0)) * (common // common_add))
    assert diagonal_bound < 1 << 59
    direct = [dot_numerator(G, edge) for edge in bonds]
    dimension = 0
    blocks = []
    tested = 0
    for mask in range(1 << len(K.passive)):
        state, (original, _) = K.matrices(mask)
        _, zz = K.states(mask)
        n = len(state)
        if not n:
            continue
        pat = sum(((state >> o & 3 != 0).astype(int) << i for i, o in enumerate(K.offset[:f])))
        wn = 1 + zz.astype(np.int64) % 2
        factor = common // K.den[0]
        assert int(abs(original.data).max(initial=0)) * factor < 1 << 59
        local = original * factor
        diag = table[0, pat] * (common // grid) + extra[pat] * (common // common_add)
        assert int(abs(diag).max(initial=0)) < 1 << 59
        local += sparse.diags(wn * diag, format='csr', dtype=np.int64)
        for idx, e in enumerate(edges, 1):
            vals = table[idx, pat]
            if not np.any(vals):
                continue
            states, (em, _) = e.matrices(mask)
            assert np.array_equal(states, state)
            factor = common // (grid * e.den[0])
            assert int(abs(vals).max(initial=0)) * factor < 1 << 59
            assert int(abs(em.data).max(initial=0)) * int(abs(vals).max(initial=0)) * factor + int(abs(local.data).max(initial=0)) < 1 << 59
            local += em.multiply((vals * factor)[:, None]).tocsr()
        local.eliminate_zeros()
        assert (local - local.T).nnz == 0
        tested += audit_entries(state, local, original, common, K.den[0], K, table, grid, extra, common_add, direct)
        dimension += n
        if sector_observer is not None:
            sector_observer(mask, state, local, common)
        if full:
            sectors = spin_flip_blocks(local, state, record) if K.n % 2 == 0 else [local]
            for j, M in enumerate(sectors):
                if not M.shape[0]:
                    continue
                components, lab = connected_components(M, directed=False)
                for k in range(components):
                    ix = np.flatnonzero(lab == k)
                    component = M[ix, :][:, ix]
                    try:
                        verdict = None
                        if hybrid and len(ix) >= 12000:
                            from hybrid_gram import verify_hybrid
                            verdict = verify_hybrid(component)
                        if verdict is None:
                            verdict = verify_block(component, verbose=False)
                    except ArithmeticError:
                        order = reverse_cuthill_mckee(component, symmetric_mode=True)
                        arranged = component[order, :][:, order]
                        power = int(abs(arranged.data).max()).bit_length() + 2
                        verdict = None
                        for bits in (18, 20, 22, 24, 26):
                            proposal = blocked_gram(arranged, power, 2.0 ** (-bits))
                            if proposal is not None and proposal['margin'] > 0:
                                verdict = proposal
                                break
                        if verdict is None:
                            raise
                    assert verdict['margin'] > 0
                    blocks.append(verdict)
                print('positive block', mask, j, M.shape[0], flush=True)
    assert dimension + comb(len(record['extra']), len(record['extra']) // 2) == comb(K.n, K.n // 2)
    if full:
        assert sum((item['n'] for item in blocks)) == dimension
    result = dict(
        coupling=str(g),
        per_dimer_lift=str(a),
        per_square_penalty=str(b),
        constant_lift=str(delta),
        orbit_differences=len(terms),
        direct_entries_checked=tested,
        total_dimension=dimension,
        common_denominator=common,
        periodic_support=dimensions,
        square_orbit_weights=squares,
        full_positivity=full,
        blocks=blocks,
    )
    if h != F(9, 100):
        result['interlayer'] = str(h)
    return result

def main():
    command = argparse.ArgumentParser()
    command.add_argument('certificate', type=Path)
    command.add_argument('--full', action='store_true')
    command.add_argument('--hybrid-gram', action='store_true',
                         help='use split dense and sparse exact integer dots for the largest blocks')
    command.add_argument('--report', type=Path)
    opt = command.parse_args()
    assert __debug__
    enable()
    spec = load_json(opt.certificate)
    parent = opt.certificate.parent / spec['parent']
    assert hashlib.sha256(parent.read_bytes()).hexdigest() == spec['parent_sha256']
    result = verify(spec, load_json(parent), opt.full, hybrid=opt.hybrid_gram)
    if opt.report:
        opt.report.write_text(json.dumps(result, indent=2) + '\n')
    print({k: v for k, v in result.items() if k != 'blocks'})
if __name__ == '__main__':
    main()
