"""Exact 4 by 4 by arbitrary even height certificate in a physical spin basis."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, lcm
from time import monotonic
import hashlib, json, resource, sys
from pathlib import Path
import numpy as np
from scipy import sparse
from tube_geometry import (
    G,
    H,
    add,
    build,
    dot,
    group,
    occupied_square,
    onsite,
    site,
    transform,
)
from tube_psd import certify_part


def freeze(snapshot, target, grid=100000, gap=F(1, 500)):
    from tube import model

    _, labels, _, _, _ = model(True)
    raw = json.loads(snapshot.read_text())
    assert raw["star"] and raw["labels"] == [list(x) for x in labels]
    ints = [round(w * grid) for w in raw["weights"]]
    for cats, amount in ((("q", "q-upper"), F(1)), (("p",), 2 * G), (("v",), H)):
        ix = [i for i, (tag, _) in enumerate(labels) if tag in cats]
        assert (amount * grid).denominator == 1
        ints[max(ix, key=lambda i: abs(ints[i]))] += int(amount * grid) - sum(
            ints[i] for i in ix
        )
    p, tri, upper = build()
    q = [None] * 8
    b = [None] * 16
    for val, (tag, ix) in zip(ints, labels):
        if tag == "q":
            for i in ix:
                q[i] = str(F(val, grid * len(ix)))
        elif tag == "p":
            for i in ix:
                b[i - 8] = str(F(val, grid * len(ix)))
        elif tag == "q-upper":
            charge = F(val, grid)
        else:
            assert tag == "v" and F(val, grid) == H
    assert None not in q + b
    data = dict(
        planar_coupling=str(G),
        vertical_coupling=str(H),
        gap=str(gap),
        bottom_dimer_weights=q,
        planar_triangle_weights=b,
        both_outer_dimers_total_weight=str(charge),
        cell_average="four over the 32 space group elements and all even translations",
    )
    target.write_text(json.dumps(data, indent=2) + "\n")


def cell_polynomial(data):
    pairs, tri, upper = build()
    out = {}
    q = list(map(F, data["bottom_dimer_weights"]))
    p = list(map(F, data["planar_triangle_weights"]))
    charge = F(data["both_outer_dimers_total_weight"])
    h = F(data["vertical_coupling"])
    g = F(data["planar_coupling"])
    assert len(q) == 8 and len(p) == 16 and sum(q) + charge == 1 and sum(p) == 2 * g

    def put(poly, w):
        for word, v in poly.items():
            add(out, word, w * v)

    for pair, w in zip(pairs, q):
        put(onsite(pair), w)
    for (pair, apex), w in zip(tri, p):
        put(dot(pair, apex), w)
    for z in (1, -1):
        neighbor = occupied_square(0, 0, z)[0]
        put(onsite(neighbor), charge / 2)
        put(dot(pairs[0], neighbor), h / 2)
    return out


def check_lattice(data):
    """Compare full physical Pauli coefficients modulo planar period four and even 3D translations."""

    def normalized(word):
        if not word:
            return ()
        # z remains unwrapped here. Every nonconstant physical word uses height span <=1.
        zmin = min(z for x, y, z, a in word)
        shift = zmin - zmin % 2
        return min(
            tuple(
                sorted(
                    ((x + dx) % 4, (y + dy) % 4, z - shift, a) for x, y, z, a in word
                )
            )
            for dx, dy in product((0, 2), repeat=2)
        )

    def put(dest, pol, w):
        for word, v in pol.items():
            add(dest, normalized(word), w * v)

    cell = cell_polynomial(data)
    imgs = {}
    for s in group():
        for word, w in cell.items():
            image = tuple((*transform((x, y, z), s), a) for x, y, z, a in word)
            add(imgs, normalized(image), F(4, len(group())) * w)
    # The reference two-by-two-by-two period cell contains eight sites.
    true = {}
    g = F(data["planar_coupling"])
    h = F(data["vertical_coupling"])
    for x, y, z in product(range(2), repeat=3):
        for a, b in ((1, 0), (0, 1)):
            put(true, dot(((x, y, z),), (site(x + a, y + b, z),)), g)
        if x == y:
            d = occupied_square(x, y, z)[0]
            up = occupied_square(x, y, z + 1)[0]
            put(true, onsite(d), F(1))
            put(true, dot(d, up), h)
    assert imgs == true
    # The average of the ten dimer projectors divided by ten equals the physical triplet number.
    pairs, _, _ = build()
    ds = [*pairs, occupied_square(0, 0, 1)[0], occupied_square(0, 0, -1)[0]]
    marks = Counter()
    for pair, s in product(ds, group()):
        corner = tuple(min(a) % 2 for a in zip(*(transform(p, s) for p in pair)))
        # Wrapped planar dimers are first lifted from their dimer anchor for the orbit type.
        if any(max(a) - min(a) > 1 for a in zip(*pair)):
            x, y, z = next(
                (x, y, 0)
                for x, y in product(range(4), repeat=2)
                if x % 2 == y % 2 and occupied_square(x, y, 0)[0] == pair
            )
            pp = (
                ((x, y, z), (x + 1, y + 1, z))
                if (x + z) % 2 == 0
                else ((x + 1, y, z), (x, y + 1, z))
            )
            corner = tuple(min(a) % 2 for a in zip(*(transform(p, s) for p in pp)))
        marks[corner] += F(4, len(ds) * len(group()))
    assert marks == {(x, x, z): F(1) for x, z in product(range(2), repeat=2)}
    return len(true)


def locations(pair):
    return tuple(4 * x + y for x, y, z in pair)


def integer_matrix(data, s):
    pairs, tri, _ = build()
    kap = F(data["gap"])
    q = [F(w) - kap / 10 for w in data["bottom_dimer_weights"]]
    p = list(map(F, data["planar_triangle_weights"]))
    qouter = F(data["both_outer_dimers_total_weight"]) / 2 - kap / 10
    assert qouter > 0 and kap > 0
    # For outer total spin s, the least number of outer triplets is s (for s=0,1,2).
    # Other outer copies of the same spin only add a nonnegative scalar.
    c = F(3, 4) * sum(q) + qouter * s
    vh = F(data["vertical_coupling"]) / 2
    bonds = Counter()
    for pair, w in zip(pairs, q):
        bonds[tuple(sorted(locations(pair)))] += w
    for (pair, apex), w in zip(tri, p):
        for a in locations(pair):
            bonds[tuple(sorted((a, *locations(apex))))] += w
    scale = 4 * lcm(*(w.denominator for w in [c, vh, *bonds.values()]))
    # Bound the absolute row sum, including the largest Dicke norm (6).
    # Symmetry sums have at most eight terms on either side of the matrix.
    row_bound = (
        6 * scale * (abs(c) + sum(map(abs, bonds.values())) + 4 * abs(vh) * (s + 1))
    )
    if s not in (0, 1, 2) or 128 * row_bound >= 2**62:
        raise ArithmeticError(
            "The integer matrix size or spin is outside the checked range"
        )

    def integer(w):
        z = w * scale
        assert z.denominator == 1
        return int(z)

    # Ancilla k labels the unnormalized fully symmetric state with k down spins among 2s.
    words = np.arange(1 << 16, dtype=np.int64)
    ndown = np.fromiter((int(i).bit_count() for i in words), dtype=np.int8)
    kval = 8 + s - ndown
    ws = np.flatnonzero((kval >= 0) & (kval <= 2 * s))
    ks = kval[ws].astype(np.int64)
    norm = np.array([comb(2 * s, int(k)) for k in ks], dtype=np.int64)
    idx = np.full(len(words), -1, dtype=np.int32)
    idx[ws] = np.arange(len(ws))
    diag = np.full(len(ws), integer(c), dtype=np.int64)
    rows = []
    cols = []
    vals = []

    def entry(take, other, factor):
        j = np.flatnonzero(take)
        i = idx[other[j]]
        assert np.all(i >= 0)
        rows.append(i)
        cols.append(j)
        vals.append(norm[i] * (factor if np.isscalar(factor) else factor[j]))

    for (a, b), w in bonds.items():
        diff = (ws >> a ^ ws >> b) & 1
        diag += integer(w / 4) * (1 - 2 * diff)
        entry(diff != 0, ws ^ (1 << a | 1 << b), integer(w / 2))
    if s:
        for a in locations(pairs[0]):
            bit = (ws >> a) & 1
            diag += integer(vh / 2) * (1 - 2 * bit) * (s - ks)
            entry(
                (bit == 0) & (ks > 0), ws ^ (1 << a), integer(vh / 2) * (2 * s - ks + 1)
            )
            entry((bit == 1) & (ks < 2 * s), ws ^ (1 << a), integer(vh / 2) * (ks + 1))
    ii = np.arange(len(ws))
    rows.append(ii)
    cols.append(ii)
    vals.append(norm * diag)
    M = sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(ws), len(ws)),
    ).tocsr()
    M.eliminate_zeros()
    assert (M - M.T).nnz == 0 and M.dtype == np.int64
    vacuum = (
        np.ones(len(ws), dtype=np.int64)
        if s == 0
        else np.zeros(len(ws), dtype=np.int64)
    )
    if s == 0:
        for pair in pairs:
            a, b = locations(pair)
            vacuum *= ((ws >> a ^ ws >> b) & 1) * (1 - 2 * ((ws >> a) & 1))
        assert np.count_nonzero(vacuum) == 256 and not np.any(M @ vacuum)
    return M, ws, idx, vacuum, scale


def reduce_matrix(M, words, idx, vacuum):
    images = []
    for gen in (lambda x, y: (y, x), lambda x, y: ((1 - y) % 4, (1 - x) % 4)):
        mapped = np.zeros(len(words), dtype=np.int64)
        for x, y in product(range(4), repeat=2):
            X, Y = gen(x, y)
            mapped |= ((words >> (4 * x + y)) & 1) << (4 * X + Y)
        images.append(idx[mapped])
    images.append(idx[words ^ 65535])
    identity = np.arange(len(words))
    for perm in images:
        assert (
            np.array_equal(perm[perm], identity) and (M[perm, :][:, perm] - M).nnz == 0
        )
    for a, b in product(images, repeat=2):
        assert np.array_equal(a[b], b[a])
    ops = []
    tags = list(product(range(2), repeat=3))
    for flags in tags:
        perm = identity
        for bit, op in zip(flags, images):
            if bit:
                perm = op[perm]
        ops.append(perm)
    table = np.array(ops)
    reps = np.flatnonzero(table.min(axis=0) == identity)
    dim = 0
    found = 0
    for character in product((1, -1), repeat=3):
        signs = np.array(
            [np.prod(np.array(character) ** tag) for tag in tags], dtype=np.int64
        )
        valid = reps[~np.any((table[:, reps] == reps) & (signs[:, None] != 1), axis=0)]
        rr = table[:, valid].T.ravel()
        cc = np.repeat(np.arange(len(valid)), len(tags))
        vv = np.tile(signs, len(valid))
        _, keep = np.unique(rr, return_index=True)
        B = sparse.coo_matrix(
            (vv[keep], (rr[keep], cc[keep])), shape=(len(words), len(valid))
        ).tocsr()
        block = (B.T @ M @ B).tocsr()
        dim += len(valid)
        coef = vacuum[valid]
        if np.any(coef):
            matches = np.array_equal(B @ coef, vacuum)
            if matches:
                assert not np.any(block @ coef)
                pivot = np.flatnonzero(coef)[0]
                ix = np.flatnonzero(np.arange(len(coef)) != pivot)
                block = block[ix, :][:, ix]
                found += 1
            else:
                assert not np.any(B.T @ vacuum)
        yield list(character), block
    assert dim == len(words) and found == int(np.any(vacuum))


def check(spec, report, scratch):
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled")
    start = monotonic()
    data = json.loads(spec.read_text())
    count = check_lattice(data)
    proofs = []
    for s in range(3):
        M, words, idx, vac, scale = integer_matrix(data, s)
        for char, b in reduce_matrix(M, words, idx, vac):
            b.sum_duplicates()
            b.eliminate_zeros()
            b.sort_indices()
            digest = hashlib.sha256(b"Problem 98 tube matrix v1\0")
            for seq in ([s, *char, scale, *b.shape], b.indptr, b.indices, b.data):
                values = np.asarray(seq, dtype=">i8")
                digest.update(len(values).to_bytes(8, "big"))
                digest.update(values.tobytes())
            result = certify_part(b, scratch)
            print("positive", s, char, b.shape[0], flush=True)
            proofs.append(
                dict(
                    environmental_spin=s,
                    character=char,
                    order=b.shape[0],
                    scale=scale,
                    matrix_sha256=digest.hexdigest(),
                    proof=result,
                )
            )
    assert len(proofs) == 24
    report.write_text(
        json.dumps(
            dict(
                certificate_sha256=hashlib.sha256(spec.read_bytes()).hexdigest(),
                g=data["planar_coupling"],
                h=data["vertical_coupling"],
                gap=data["gap"],
                planar_sizes=[4, 4],
                even_heights="all >= 4",
                exact_pauli_orbits=count,
                all_positive=True,
                proofs=proofs,
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                * (1 if sys.platform == "darwin" else 1024),
                seconds=round(monotonic() - start, 3),
            ),
            indent=2,
        )
        + "\n"
    )
    print("all 24 blocks certified", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("operation", choices=("freeze", "verify"))
    ap.add_argument("input", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp"))
    z = ap.parse_args()
    if z.operation == "freeze":
        freeze(z.input, z.output)
    else:
        check(z.input, z.output, z.scratch)
