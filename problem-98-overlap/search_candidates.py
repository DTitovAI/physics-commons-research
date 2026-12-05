"""Shared conditional exchange expectations on rigidly congruent overlapping spin motifs."""
import argparse, json, os
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import sys
sys.path[:0] = [str(Path(__file__).resolve().parent.parent / name) for name in ('problem-98-continuation', 'problem-98-mixed')]
import clarabel
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh, ArpackNoConvergence
from quadratic import enable
from fusion import LocalPencil
from certificate import dot, group, transform
from mixed_cells import endpoints
from verify_mixed import spin_flip_blocks
from rescale_test import pencil

def translate_blocks(blocks, sym):
    image = [tuple(sorted((transform(p, sym) for p in b))) for b in blocks]
    org = tuple((x - x % 2 for x in min((p for b in image for p in b))))
    return tuple((tuple((tuple((x - o for (x, o) in zip(p, org))) for p in b)) for b in image))

def orbit(groups, bonds, e, S):
    if e == 0:
        items = [groups[i] for i in range(len(groups)) if S >> i & 1]
        return ('q', min((tuple(sorted(translate_blocks(items, s))) for s in group())))
    (a, b) = bonds[e - 1]
    items = [a, b] + [groups[i] for i in range(len(groups)) if S >> i & 1]
    images = []
    for s in group():
        row = translate_blocks(items, s)
        images.append((tuple(sorted(row[:2])), tuple(sorted(row[2:]))))
    return ('e', min(images))

def bond_data(rec, core, extra_terms):
    raw_groups = [endpoints(c) for c in rec['points']] + [(tuple(p),) for p in rec['extra']]
    groups = core.groups
    f = core.f
    candidates = set()
    for (kind, *args) in rec['operators']:
        if kind not in ('p', 'v', 'w'):
            continue
        (i, j, k) = args
        a = tuple(sorted(raw_groups[i]))
        b = tuple(sorted(raw_groups[j])) if k >= 2 else (raw_groups[j][k],)
        candidates.add(tuple(sorted((a, b))))
    if extra_terms:
        for (i, j) in combinations(range(f), 2):
            ca = tuple((min(c) for c in zip(*groups[i])))
            cb = tuple((min(c) for c in zip(*groups[j])))
            (dx, dy, dz) = [abs(x - y) for (x, y) in zip(ca, cb)]
            if max(dx, dy) + dz <= 2:
                candidates.add(tuple(sorted((tuple(sorted(groups[i])), tuple(sorted(groups[j]))))))
    if os.getenv('PC98_PAIR_TRANSFER'):
        for (i, j) in combinations(sorted(core.active), 2):
            if max(i, j) >= f:
                continue
            centers = [tuple((min((point[d] for point in groups[k])) for d in range(3))) for k in (i, j)]
            changes = [a - b for (a, b) in zip(*centers)]
            (x, y, z) = changes
            if (abs(x - y) + abs(x + y)) // 2 + abs(z) != 1:
                continue
            for a in groups[i]:
                for b in groups[j]:
                    candidates.add(tuple(sorted(((a,), (b,)))))
    if os.getenv('PC98_CROSS_LAYER'):
        active_ends = sorted(set(core.active) | set(range(f, len(groups))))
        for (i, j) in combinations(active_ends, 2):
            for a in groups[i]:
                for b in groups[j]:
                    (dx, dy, dz) = [abs(x - y) for (x, y) in zip(a, b)]
                    if max(dx, dy) <= 3 and dx + dy + dz <= 4 and (dz <= 1):
                        candidates.add(tuple(sorted(((a,), (b,)))))
    if os.getenv('PC98_EXPANDED'):
        active_or_single = sorted(set(core.active) | set(range(f, len(groups))))
        for i in range(f):
            for j in active_or_single:
                if i == j:
                    continue
                for b in groups[j]:
                    candidates.add(tuple(sorted((tuple(sorted(groups[i])), (b,)))))
            for j in range(i):
                candidates.add(tuple(sorted((tuple(sorted(groups[i])), tuple(sorted(groups[j]))))))
    return sorted(candidates)

def features(core, bonds, order):
    """Generate a spanning list of differences within each physical symmetry orbit."""
    groups = core.groups[:core.f]
    classes = defaultdict(list)
    pairs = []
    for size in range(1, len(groups)):
        families = defaultdict(list)
        for members in combinations(range(len(groups)), size):
            mask = sum((1 << i for i in members))
            families[orbit(groups, bonds, 0, mask)].append(mask)
        for masks in families.values():
            pairs.extend(((mask, masks[0]) for mask in masks[1:]))
    terms = [(0, a, 0, b) for (a, b) in pairs]
    f = len(groups)
    for (e, edge) in enumerate(bonds, 1):
        support = set(edge[0] + edge[1])
        rest = [i for (i, gr) in enumerate(groups) if not support.intersection(gr)]
        singleton = all((len(b) == 1 for b in edge))
        orders = range(1, min(order, 4 if os.getenv('PC98_EXPANDED') else 2) + 1) if singleton else range(order + 1)
        for d in orders:
            for ix in combinations(rest, d):
                mask = sum((1 << i for i in ix))
                classes[orbit(groups, bonds, e, mask)].append((e, mask))
    for family in classes.values():
        if len(family) > 1:
            terms.extend(((*a, *family[0]) for a in family[1:]))
    return terms

def sub_sums(table, direction):
    table = np.ascontiguousarray(table.copy())
    P = table.shape[1]
    bit = 1
    while bit < P:
        shape = table.reshape(table.shape[0], -1, 2, bit)
        if direction == 'down':
            shape[:, :, 1, :] += shape[:, :, 0, :]
        else:
            shape[:, :, 0, :] += shape[:, :, 1, :]
        bit *= 2
    return table

class QuantumBlock:
    """Sparse Rayleigh quotients and subgradients for one conserved sector."""

    def __init__(self, base, slope, edge_matrices, norm, patterns, pat_scale, tag, pattern_count):
        self.norm = norm
        self.pattern = patterns
        self.count = pattern_count
        self.scale = pat_scale
        mats = []
        D = sparse.diags(norm)
        for M in [base, slope, *edge_matrices]:
            v = (D @ M @ D).tocsr()
            v.sort_indices()
            v.eliminate_zeros()
            mats.append(v)
        pattern = sparse.eye(len(norm), format='csr')
        for a in mats:
            ap = a.copy()
            ap.data.fill(1)
            pattern += ap
        pattern.sort_indices()
        self.template = pattern
        row = np.repeat(np.arange(len(norm), dtype=np.int64), np.diff(pattern.indptr))
        col = pattern.indices
        keys = row * len(norm) + col
        self.packed = []
        for a in mats:
            rr = np.repeat(np.arange(len(norm), dtype=np.int64), np.diff(a.indptr))
            kk = rr * len(norm) + a.indices
            positions = np.searchsorted(keys, kk).astype(np.int32)
            assert np.array_equal(keys[positions], kk)
            self.packed.append((positions, a.data.copy(), patterns[rr], a))
        self.base = np.zeros(len(keys))
        (i, x, _, _) = self.packed[0]
        self.base[i] = x
        self.diag_ix = np.searchsorted(keys, np.arange(len(norm), dtype=np.int64) * (len(norm) + 1)).astype(np.int32)
        self.rng = np.random.default_rng(2007 + tag)
        self.prev = self.rng.standard_normal(len(norm))
        self.n = len(norm)

    def ray(self, dg, coefs, base_factor=1.0):
        data = self.base.copy() * base_factor
        (i, a, _, _) = self.packed[1]
        data[i] += dg * a
        data[self.diag_ix] += coefs[0, self.pattern] * self.scale
        for (j, (i, x, p, _)) in enumerate(self.packed[2:], 1):
            data[i] += x * coefs[j, p]
        self.template.data = data
        start = self.prev + self.rng.standard_normal(self.n) * (0.45 / np.sqrt(self.n))
        if not np.any(data):
            ev = np.array([0.0])
            vs = (start / np.linalg.norm(start))[:, None]
        elif self.n < 70:
            (ev, vs) = eigh(self.template.toarray(), subset_by_index=[0, 0])
        else:
            try:
                (ev, vs) = eigsh(self.template, k=1, which='SA', ncv=32, tol=1e-08, v0=start, maxiter=650)
            except ArpackNoConvergence:
                (ev, vs) = eigsh(self.template, k=1, which='SA', ncv=64, tol=3e-07, v0=self.rng.standard_normal(self.n), maxiter=1800)
        vec = vs[:, 0]
        self.prev = vec
        z = np.empty((len(self.packed) - 1, self.count))
        z[0] = np.bincount(self.pattern, vec * vec * self.scale, minlength=self.count)
        for (j, (_, _, _, m)) in enumerate(self.packed[2:], 1):
            z[j] = np.bincount(self.pattern, vec * (m @ vec), minlength=self.count)
        b = float(vec @ (self.packed[0][-1] @ vec))
        s = float(vec @ (self.packed[1][-1] @ vec))
        return (float(ev[0]), b, s, sub_sums(z, 'up'))

def prepare(rec, order, extra, normalized=True):
    """Construct normalized Hermitian pencils in each conserved occupation and spin-flip sector."""
    (g, k) = pencil(rec)
    bonds = bond_data(rec, k, extra)
    terms = features(k, bonds, order)
    print('symmetry coordinates', len(terms), 'bonds', len(bonds), 'groups', k.groups, flush=True)
    edges = [LocalPencil(dot(a, b), {}, declared_groups=k.groups) for (a, b) in bonds]
    for e in edges:
        assert set(e.active) <= set(k.active)
        e.active = k.active
        e.passive = k.passive
    blocks = []
    f = k.f
    P = 1 << f
    for mask in range(1 << len(k.passive)):
        (state, (a, b)) = k.matrices(mask)
        (_, zs) = k.states(mask)
        n = len(state)
        if not n:
            continue
        pat = sum(((state >> off & 3 != 0).astype(int) << i for (i, off) in enumerate(k.offset[:f])))
        count = np.array([max(1, p.bit_count()) for p in range(P)])
        fl = state.copy()
        sg = np.ones(n, dtype=int)
        for j in range(f):
            code = state >> 2 * j & 3
            fl ^= (code & 1) << 2 * j + 1
            sg[code == 0] *= -1
        fl ^= (1 << len(rec['extra'])) - 1 << 2 * f
        idx = np.arange(n)
        even = k.n % 2 == 0
        if even:
            perm = np.searchsorted(state, fl)
            assert np.array_equal(state[perm], fl)
            pairs = idx[idx < perm]
            fixed = idx[idx == perm]

        def split(M):
            return spin_flip_blocks(M, state, rec) if even else [M]
        base = split(a)
        slope = split(b)
        lists = [[] for _ in base]
        for e in edges:
            (st, (em, other)) = e.matrices(mask)
            assert np.array_equal(st, state)
            pieces = split(em) if em.nnz else [sparse.csr_matrix(v.shape, dtype=np.int64) for v in base]
            for (ls, ma) in zip(lists, pieces):
                ls.append(ma.astype(float) / e.den[0])
        for (j, ma) in enumerate(base):
            rep = np.r_[pairs, fixed[sg[fixed] == (1 if j == 0 else -1)]] if even else idx
            fn = np.r_[np.full(len(pairs), 2.0), np.ones(len(rep) - len(pairs))] if even else np.ones(n)
            pn = pat[rep]
            sc = f / count[pn] if normalized else np.ones(len(pn))
            norm = np.sqrt(sc / (fn * (1 + zs[rep] % 2)))
            blocks.append(QuantumBlock(ma.astype(float) / k.den[0], slope[j].astype(float) / k.den[1], lists[j], norm, pn, sc, 2 * mask + j, P))
        print('built', mask, 'out of', 1 << len(k.passive), flush=True)
    return (float(g), k.groups, bonds, terms, blocks)

def solve(rec, out, steps, order, extra, seed=None):
    """Use violated Rayleigh inequalities as cuts for unrestricted stability."""
    (g, groups, bonds, terms, blocks) = prepare(rec, order, extra)
    f = len(rec['points'])
    P = 1 << f
    (e1, m1, e2, m2) = np.array(terms, dtype=np.int32).T
    n = len(terms)
    x = np.zeros(n + 1)
    center = x.copy()
    best = g
    nu = 28.0
    rays = []
    rng = np.random.default_rng(631)
    if seed:
        saved = json.loads(Path(seed).read_text())
        oldb = [tuple((tuple((tuple(p) for p in end)) for end in pair)) for pair in saved['bonds']]

        def key(a, m, b, k, bs):
            return (bs[a - 1] if a else (), m, bs[b - 1] if b else (), k)
        wanted = {key(*row, oldb): v for (row, v) in zip(saved['terms'], saved['vector'][1:])}
        net = {}
        for ((edge, mask, other, mark), value) in wanted.items():
            net[edge, mask] = net.get((edge, mask), 0.0) + value
            net[other, mark] = net.get((other, mark), 0.0) - value
        x[0] = saved['vector'][0]
        x[1:] = [net.get(key(*row, bonds)[:2], 0.0) for row in terms]
        center = x.copy()
        recovered = {}
        for (row, value) in zip(terms, x[1:]):
            (edge, mask, other, mark) = key(*row, bonds)
            recovered[edge, mask] = recovered.get((edge, mask), 0.0) + value
            recovered[other, mark] = recovered.get((other, mark), 0.0) - value
        assert max((abs(recovered.get(k, 0.0) - net.get(k, 0.0)) for k in set(net) | set(recovered))) < 1e-09
        print('loaded original overlap coefficients', len(wanted), 'into', len(terms), flush=True)
    norms = np.array([1 + max(int(a).bit_count(), int(b).bit_count()) * 0.22 for (a, b) in zip(m1, m2)])
    for it in range(steps):
        cf = np.zeros((1 + len(bonds), P))
        np.add.at(cf, (e1, m1), x[1:])
        np.add.at(cf, (e2, m2), -x[1:])
        cc = sub_sums(cf, 'down')
        vs = []
        for bl in blocks:
            (v, b, s, gr) = bl.ray(x[0], cc)
            grad = gr[e1, m1] - gr[e2, m2]
            assert abs(v - (b + s * x[0] + grad @ x[1:])) < 1.5e-06
            vs.append(v)
            rays.append(np.r_[b, s, grad])
        mu = min(vs)
        fraction = 0.865 / (0.865 + max(-mu, 0))
        guar = (g + x[0]) * fraction
        if it == 0 or guar > best + 1e-09:
            best = guar
            center = x.copy()
            nu = max(0.35, nu * 0.88)
            out.write_text(json.dumps(dict(base=g, groups=groups, bonds=bonds, terms=terms, vector=x.tolist(), margin=mu, guarantee=guar, iteration=it)) + '\n')
        else:
            nu = min(130.0, nu * 1.11)
        A = np.array(rays)
        B = A[:, 1:]
        rhs = A[:, 0] - 2e-06
        if len(A) > 185:
            ranks = np.minimum(rhs + B @ x, rhs + B @ center)
            pick = np.argsort(ranks)[:140]
            A = A[pick]
            B = A[:, 1:]
            rhs = A[:, 0] - 2e-06
            rays = list(A)
        lb = np.r_[max(-0.004, center[0] - 0.0025), np.maximum(-0.07, center[1:] - 0.01)]
        ub = np.r_[min(0.63 - g, best - g + 0.0055), np.minimum(0.07, center[1:] + 0.01)]
        if lb[0] > ub[0]:
            lb[0] = -0.005
        diag = np.r_[0.35, nu * norms]
        q = -diag * center
        q[0] -= 1
        constraint = sparse.vstack([-sparse.csc_matrix(B), sparse.eye(n + 1), -sparse.eye(n + 1)], format='csc')
        rr = np.r_[rhs, ub, -lb]
        opt = clarabel.DefaultSettings()
        opt.verbose = False
        opt.tol_feas = 1e-08
        opt.tol_gap_abs = 1e-08
        opt.max_iter = 140
        prob = clarabel.DefaultSolver(sparse.diags(diag, format='csc'), q, constraint, rr, [clarabel.NonnegativeConeT(len(rr))], opt)
        ans = prob.solve()
        if str(ans.status) not in ('Solved', 'AlmostSolved'):
            print('master', ans.status, 'constraints', len(B), flush=True)
            break
        x = np.array(ans.x)
        if not it % 3:
            print(it, 'best', best, 'trial', g + x[0], 'margin', mu, 'regularization', nu, flush=True)
    print('finished quantum marginals', best, flush=True)

def run(rec, out, niter, order, extra, normalized, penalty, seed=None, backtrack=False):
    """Maximize the target-energy floor or a specified square-penalty floor."""
    (g, groups, bonds, terms, blocks) = prepare(rec, order, extra, normalized)
    f = len(rec['points'])
    P = 1 << f
    dG = 0.63 - g
    (e1, m1, e2, m2) = np.array(terms, dtype=np.int32).T
    n = len(terms)
    center = np.zeros(n)
    z = center.copy()
    best = -10.0
    nu = 35.0 if backtrack else 7.0
    backtracks = 0
    step_gain = 0.014 if normalized else 0.003
    row_limit, retained_rows, delta = 205, 155, 0.012
    if backtrack:
        step_gain = 0.002 if normalized else 0.00065
        row_limit, retained_rows, delta = 340, 235, 0.0035
    rays = []
    if seed:
        data = json.loads(Path(seed).read_text())
        assert data['terms'] == list(map(list, terms))
        z = np.array(data['weights'])
        center = z.copy()
    if penalty:
        anchors = [tuple((min(s) for s in zip(*pair))) for pair in groups[:f]]
        ds = [((x - y) // 2, (x + y) // 2, z) for (x, y, z) in anchors]
        lookup = {point: i for (i, point) in enumerate(ds)}
        faces = []
        for (u, v, layer) in ds:
            face = [(u, v, layer), (u + 1, v, layer), (u, v + 1, layer), (u + 1, v + 1, layer)]
            if all((p in lookup for p in face)):
                faces.append([lookup[p] for p in face])
        assert faces
        marks = [sum((1 << i for i in face)) for face in faces]
        print('square masks', marks, flush=True)
    else:
        marks = []
    norm = np.array([1 + max(int(a).bit_count(), int(b).bit_count()) * 0.17 for (a, b) in zip(m1, m2)])
    for it in range(niter):
        cf = np.zeros((len(bonds) + 1, P))
        np.add.at(cf, (e1, m1), z)
        np.add.at(cf, (e2, m2), -z)
        for m in marks:
            cf[0, m] += penalty / len(marks)
        cc = sub_sums(cf, 'down')
        vs = []
        for bl in blocks:
            (v, b, sl, gr) = bl.ray(dG, cc)
            grad = gr[e1, m1] - gr[e2, m2]
            base = b + dG * sl
            if marks:
                base += penalty * sum((gr[0, m] for m in marks)) / len(marks)
            assert abs(v - base - grad @ z) < 1.5e-06
            vs.append(v)
            rays.append(np.r_[base, grad])
        val = min(vs)
        if it == 0 or val > best + 3e-09:
            best = val
            center = z.copy()
            nu = max(0.27, 0.86 * nu)
            backtracks = 0
            out.write_text(json.dumps(dict(base=g, groups=groups, bonds=bonds, terms=terms, weights=z.tolist(), floor=best, iteration=it, penalty=penalty, masks=marks, normalized=normalized)) + '\n')
        elif backtrack:
            nu = min(160.0, nu * 1.06)
            if backtracks < 3 and np.max(np.abs(z-center)) > 6e-6:
                z = (z+center)/2
                backtracks += 1
                continue
            backtracks = 0
        else:
            nu = min(120.0, nu * 1.11)
        A = np.array(rays)
        B = A[:, 1:]
        rhs = A[:, 0]
        if len(A) > row_limit:
            ranks = np.minimum(rhs + B @ z, rhs + B @ center)
            ix = np.argsort(ranks)[:retained_rows]
            A = A[ix]
            B = A[:, 1:]
            rhs = A[:, 0]
            rays = list(A)
        zn = len(z)
        lb = np.r_[best - 0.05, np.maximum(-0.18, center - delta)]
        ub = np.r_[best + step_gain, np.minimum(0.18, center + delta)]
        diag = np.r_[0.2, nu * norm]
        q = np.r_[-1.0 - 0.2 * best, -nu * norm * center]
        C = sparse.vstack([sparse.csc_matrix(np.c_[np.ones(len(A)), -B]), sparse.eye(zn + 1), -sparse.eye(zn + 1)], format='csc')
        bb = np.r_[rhs, ub, -lb]
        opts = clarabel.DefaultSettings()
        opts.verbose = False
        opts.tol_feas = 1e-08
        opts.tol_gap_abs = 1e-08
        sol = clarabel.DefaultSolver(sparse.diags(diag, format='csc'), q, C, bb, [clarabel.NonnegativeConeT(len(bb))], opts).solve()
        if str(sol.status) not in ('Solved', 'AlmostSolved'):
            raise ArithmeticError(sol.status)
        z = np.array(sol.x[1:])
        pred = sol.x[0]
        if it % 4 == 0:
            print(it, 'best', best, 'trial', val, 'master', pred, 'regularization', nu, flush=True)
    print('finished', best, flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['unrestricted', 'energy', 'square', 'triplet'])
    parser.add_argument('parent', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--steps', type=int, default=100)
    parser.add_argument('--seed', type=Path)
    parser.add_argument('--order', type=int, default=3)
    parser.add_argument('--expanded-exchanges', action='store_true')
    parser.add_argument('--square-coefficient', type=float, default=1)
    parser.add_argument('--pair-exchanges', action='store_true')
    parser.add_argument('--longer-exchanges', action='store_true')
    parser.add_argument('--backtrack', action='store_true', help='use shorter steps and test intermediate target-floor coefficients')
    args = parser.parse_args()
    enable()
    if args.pair_exchanges:
        os.environ['PC98_PAIR_TRANSFER'] = 'yes'
    if args.longer_exchanges:
        os.environ['PC98_CROSS_LAYER'] = 'yes'
    if args.expanded_exchanges:
        os.environ['PC98_EXPANDED'] = 'yes'
    parent = json.loads(args.parent.read_text())
    if args.mode == 'unrestricted':
        solve(parent, args.output, args.steps, args.order, True, args.seed)
    else:
        with_square = args.mode == 'square'
        run(parent, args.output, args.steps, args.order, True, with_square or args.mode == 'triplet', args.square_coefficient if with_square else 0, args.seed, args.backtrack)
if __name__ == '__main__':
    main()
