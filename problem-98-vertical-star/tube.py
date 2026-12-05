"""A full periodic 4 by 4 plane with one vertical neighbor, for a tube of any even height."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse, json
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.optimize import linprog
import sys
from tube_psd import PREVIOUS
from tube_geometry import (
    G,
    H,
    site,
    occupied_square,
    build,
    add,
    dot,
    onsite,
    group,
    transform,
)

sys.path[:0] = [
    str(PREVIOUS.parent / folder)
    for folder in ("problem-98-continuation", "problem-98-mixed")
]
from fusion import LocalPencil
from verify_mixed import spin_flip_blocks


def parity_norms(states, f):
    fl = states.copy()
    sign = np.ones(len(states), dtype=int)
    occ = np.zeros(len(states), dtype=int)
    zero = np.zeros_like(occ)
    for i in range(f):
        c = states >> (2 * i) & 3
        fl ^= (c & 1) << (2 * i + 1)
        sign[c == 0] *= -1
        occ += c != 0
        zero += (c & 1) == 0
    fixed = np.flatnonzero(fl == states)
    pairs = np.flatnonzero(states < fl)
    for parity in (1, -1):
        rep = np.r_[pairs, fixed[sign[fixed] == parity]]
        parity_norm = np.r_[np.full(len(pairs), 2.0), np.ones(len(rep) - len(pairs))]
        yield np.sqrt(f / (occ[rep] * (1 + zero[rep] % 2) * parity_norm))


def planar_orbits(pairs, triangles):
    """Local stabilizer only reduces the search without imposing any physical identity."""
    root = pairs[0]
    sym = []
    for s in group():
        for dx, dy in product((0, 2), repeat=2):

            def act(p, s=s, dx=dx, dy=dy):
                x, y, z = transform(p, s)
                return site(x + dx, y + dy, z)

            if (
                tuple(sorted(map(act, root))) == root
                and tuple(sorted(map(act, occupied_square(0, 0, 1)[0])))
                == occupied_square(0, 0, 1)[0]
            ):
                sym.append(act)

    def signature(parts):
        return min(
            tuple(tuple(sorted(fn(p) for p in part)) for part in parts) for fn in sym
        )

    tags = [("q", signature((p,))) for p in pairs] + [
        ("p", signature(t)) for t in triangles
    ]
    return [[i for i, t in enumerate(tags) if t == tag] for tag in sorted(set(tags))]


def model(star=False):
    pairs, triangles, upper = build()
    extra = [upper, occupied_square(0, 0, -1)[0]] if star else [upper]
    groups = pairs + extra
    operators = [onsite(p) for p in pairs] + [dot(*t) for t in triangles]
    idx = planar_orbits(pairs, triangles)
    bundles = []
    labels = []
    for ix in idx:
        combined = {}
        for i in ix:
            for w, c in operators[i].items():
                add(combined, w, c / F(len(ix)))
        bundles.append(combined)
        labels.append(("q" if ix[0] < 8 else "p", ix))
    charge = {}
    vertical = {}
    for neighbor in extra:
        for poly, acc in (
            (onsite(neighbor), charge),
            (dot(pairs[0], neighbor), vertical),
        ):
            for w, v in poly.items():
                add(acc, w, v / len(extra))
    bundles.extend([charge, vertical])
    labels.extend([("q-upper", [0]), ("v", [0])])
    base = [
        F(len(ix), 8)
        if tag == "q"
        else G * F(len(ix), 8)
        if tag == "p"
        else H
        if tag == "v"
        else F(0)
        for tag, ix in labels
    ]
    poly = {}
    for w, op in zip(base, bundles):
        for k, v in op.items():
            add(poly, k, w * v)
    reference = LocalPencil(poly, {}, declared_groups=groups)
    assert reference.passive == list(range(8, len(groups)))
    return dict(points=groups, extra=[]), labels, base, bundles, reference


def sectors(star=False):
    rec, labels, base, bundles, ref = model(star)
    pencils = [LocalPencil(poly, {}, declared_groups=ref.groups) for poly in bundles]
    for k in pencils:
        assert set(k.active) <= set(ref.active)
        k.active, k.passive = ref.active, ref.passive
    blocks = []
    for mask in [0, 1, 3] if star else [0, 1]:
        st, _ = ref.states(mask)
        norms = list(parity_norms(st, len(ref.groups)))
        lists = [[], []]
        for k in pencils:
            states, (M, _) = k.matrices(mask)
            assert np.array_equal(st, states)
            split = (
                spin_flip_blocks(M, st, rec)
                if M.nnz
                else [
                    sparse.csr_matrix((len(n), len(n)), dtype=np.int64) for n in norms
                ]
            )
            for ix, (part, n) in enumerate(zip(split, norms)):
                D = sparse.diags(n)
                lists[ix].append((D @ (part.astype(float) / k.den[0]) @ D).tocsr())
        blocks.extend(lists)
    return labels, np.asarray(base, dtype=float), blocks


def search(out, steps, star=False, seed=None):
    labels, base, blocks = sectors(star)
    p = len(base)
    Aeq = np.array(
        [
            [tag in ("q", "q-upper") for tag, _ in labels],
            [tag == "p" for tag, _ in labels],
            [tag == "v" for tag, _ in labels],
        ],
        float,
    )
    beq = np.array([1.0, 2 * float(G), float(H)])
    assert np.allclose(Aeq @ base, beq)
    rng = np.random.default_rng(23)
    old = [rng.normal(size=block[0].shape[0]) for block in blocks]
    weights = np.array(json.loads(seed.read_text())["weights"]) if seed else base.copy()
    rows = []
    best = -10.0
    center = weights.copy()
    for i in range(steps):
        scores = []
        for j, items in enumerate(blocks):
            op = sum(v * m for v, m in zip(weights, items) if v)
            n = op.shape[0]
            ev, vec = eigsh(
                op,
                k=1,
                which="SA",
                v0=old[j] + 0.15 * rng.normal(size=n) / np.sqrt(n),
                tol=6e-9,
                ncv=35,
            )
            v = vec[:, 0]
            old[j] = v
            grad = np.array([v @ (m @ v) for m in items])
            assert abs(ev[0] - weights @ grad) < 1e-7
            rows.append(grad)
            scores.append(float(ev[0]))
        val = min(scores)
        if val > best:
            best = val
            center = weights.copy()
            out.write_text(
                json.dumps(
                    dict(
                        star=star,
                        labels=labels,
                        weights=center.tolist(),
                        estimate=best,
                        iteration=i,
                    ),
                    indent=2,
                )
                + "\n"
            )
        if i % 4 == 0:
            print(i, best, scores, flush=True)
        if best > 0.002:
            break
        radius = 0.03 if i < 14 else 0.016 if i < 35 else 0.009
        constraints = np.c_[np.ones(len(rows)), -np.asarray(rows)]
        result = linprog(
            np.r_[-1.0, np.zeros(p)],
            A_ub=constraints,
            b_ub=np.zeros(len(rows)),
            A_eq=np.c_[np.zeros(3), Aeq],
            b_eq=beq,
            bounds=[
                (-1, min(0.05, best + 0.025)),
                *[(z - radius, z + radius) for z in center],
            ],
            method="highs",
        )
        assert result.success, result.message
        weights = 0.65 * result.x[1:] + 0.35 * center
    print("finished", best, flush=True)


def check_frozen(spec, out):
    """Numerical cross-check in the original dimer basis using the frozen rational weights."""
    import hashlib

    data = json.loads(spec.read_text())
    labels, _, blocks = sectors(star=True)
    q = list(map(F, data["bottom_dimer_weights"]))
    b = list(map(F, data["planar_triangle_weights"]))
    charge = F(data["both_outer_dimers_total_weight"])
    h = F(data["vertical_coupling"])
    weights = []
    for tag, indices in labels:
        if tag == "q":
            values = [q[i] for i in indices]
        elif tag == "p":
            values = [b[i - 8] for i in indices]
        else:
            values = [charge if tag == "q-upper" else h]
        assert len(set(values)) == 1
        weights.append(float(sum(values)))
    floors = []
    for k, items in enumerate(blocks):
        op = sum(a * m for a, m in zip(weights, items) if a)
        eigenvalue = eigsh(
            op,
            k=1,
            which="SA",
            tol=2e-10,
            ncv=35,
            v0=np.random.default_rng(566 + k).normal(size=op.shape[0]),
            return_eigenvectors=False,
        )[0]
        floors.append(
            dict(
                outer_triplet_mask=(0, 1, 3)[k // 2],
                spin_flip_parity=(1, -1)[k % 2],
                dimension=op.shape[0],
                estimated_triplet_floor=float(eigenvalue),
            )
        )
    assert min(v["estimated_triplet_floor"] for v in floors) > float(F(data["gap"]))
    report = dict(
        certificate_sha256=hashlib.sha256(spec.read_bytes()).hexdigest(),
        basis="full ten-dimer product basis before outside angular-momentum reduction",
        method="numerical only; exact positivity is in tube-proof.json",
        sectors=floors,
    )
    out.write_text(json.dumps(report, indent=2) + "\n")
    print("Cross-check", [round(v["estimated_triplet_floor"], 8) for v in floors])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--steps", type=int, default=80)
    ap.add_argument("--star", action="store_true")
    ap.add_argument("--seed", type=Path)
    ap.add_argument("--check-weights", type=Path)
    z = ap.parse_args()
    if z.check_weights:
        check_frozen(z.check_weights, z.out)
    else:
        search(z.out, z.steps, z.star, z.seed)
