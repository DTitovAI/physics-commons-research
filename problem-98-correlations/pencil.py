"""Numerical exploration of consistent expectations on overlapping dimer fragments.

This file only searches. Integer verification is separate and does not use the
matrix caches or assume the approximated eigenvectors are correct.
"""

import sys, os, json, gzip, time, pickle, argparse
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
PRE = HERE.parent / "problem-98-vertical-star"
if not PRE.exists():
    PRE = HERE.parent / "problem-98-joined"
PREV = HERE.parent / "problem-98-overlap"
if not PREV.exists():
    PREV = HERE.parents[1] / "research-2026-12-05" / "problem-98-overlap"
sys.path[:0] = [str(PRE), str(PREV)]
import overlap_verify as joined
from overlap_verify import enable, load_json
from fusion import LocalPencil
from certificate import dot, onsite, group, transform, add
from quadratic import jordan, expanded_atoms
from verify_mixed import spin_flip_blocks
import search_candidates as sc

enable()


def jsonload(p):
    return json.loads(
        gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
    )


def jwrite(p, d):
    b = (json.dumps(d, separators=(",", ":")) + "\n").encode()
    tmp = p.with_suffix(".tmp")
    tmp.write_bytes(gzip.compress(b, mtime=0) if p.suffix == ".gz" else b)
    tmp.replace(p)


def layout(parent, seed):
    rec = load_json(parent)
    raw = jsonload(seed)
    g, k = sc.pencil(rec)
    bonds = [tuple(tuple(tuple(s) for s in b) for b in e) for e in raw["bonds"]]
    assert json.loads(json.dumps(k.groups)) == raw["groups"]
    return rec, raw, g, k, bonds


def build(parent, seed, dest):
    dest.mkdir(exist_ok=True, parents=True)
    rec, raw, g, k, bonds = layout(parent, seed)
    print("base", g, "active", k.active, "passive", k.passive, flush=True)
    eitems = [LocalPencil(dot(a, b), {}, declared_groups=k.groups) for a, b in bonds]
    f = k.f
    for e in eitems:
        assert set(e.active) <= set(k.active)
        e.active, e.passive = k.active, k.passive
    for mask in range(1 << len(k.passive)):
        t = time.time()
        outpath = dest / f"{mask}.pkl"
        if outpath.exists():
            continue
        state, (a, b) = k.matrices(mask)
        _, zs = k.states(mask)
        assert len(state) and k.n % 2 == 0
        pat = sum(
            (
                (state >> off & 3 != 0).astype(int) << i
                for i, off in enumerate(k.offset[:f])
            )
        )
        fl = state.copy()
        sg = np.ones(len(state), dtype=int)
        for j in range(f):
            c = state >> 2 * j & 3
            fl ^= (c & 1) << (2 * j + 1)
            sg[c == 0] *= -1
        fl ^= ((1 << len(rec["extra"])) - 1) << (2 * f)
        pairs = np.where(state < fl)[0]
        fixed = np.where(state == fl)[0]
        blocks = []
        for i, (u, v) in enumerate(
            zip(spin_flip_blocks(a, state, rec), spin_flip_blocks(b, state, rec))
        ):
            rep = np.r_[pairs, fixed[sg[fixed] == 1 - 2 * i]]
            fn = np.r_[np.full(len(pairs), 2.0), np.ones(len(rep) - len(pairs))]
            pn = pat[rep]
            scale = f / np.array([int(p).bit_count() for p in pn])
            norm = np.sqrt(scale / (fn * (1 + zs[rep] % 2)))
            D = sparse.diags(norm)
            blocks.append(
                dict(
                    norm=norm,
                    pat=pn,
                    scale=scale,
                    base=(D @ u @ D / k.den[0]).tocsr(),
                    slope=(D @ v @ D / k.den[1]).tocsr(),
                    edges=[],
                    mask=mask,
                    parity=1 - 2 * i,
                )
            )
        for e in eitems:
            st, (em, _) = e.matrices(mask)
            assert np.array_equal(st, state)
            sp = (
                spin_flip_blocks(em, state, rec)
                if em.nnz
                else [sparse.csr_matrix(bl["base"].shape) for bl in blocks]
            )
            for bl, m in zip(blocks, sp):
                D = sparse.diags(bl["norm"])
                a = (D @ m @ D / e.den[0]).tocsr()
                a.eliminate_zeros()
                bl["edges"].append(a)
        for bl in blocks:
            n = len(bl["pat"])
            matrices = [bl["base"], bl["slope"]] + bl.pop("edges")
            u = sparse.eye(n, format="csr")
            for a in matrices:
                z = a.copy()
                z.data[:] = 1
                u += z
            u.sort_indices()
            row = np.repeat(np.arange(n, dtype=np.int32), np.diff(u.indptr))
            keys = row.astype(np.int64) * n + u.indices

            def pack(a):
                rr = np.repeat(np.arange(n, dtype=np.int32), np.diff(a.indptr))
                return np.searchsorted(
                    keys, rr.astype(np.int64) * n + a.indices
                ).astype(np.int32)

            for name, a in zip(("base", "slope"), matrices[:2]):
                val = np.zeros(len(row))
                val[pack(a)] = a.data
                bl[name] = val
            di = np.where(row == u.indices)[0].astype(np.int32)
            assert len(di) == n
            bl.update(row=row, col=u.indices, ptr=u.indptr, di=di)
            ifrom = []
            ito = []
            value = []
            for e, a in enumerate(matrices[2:], 1):
                pos = pack(a)
                ifrom.append(e * (1 << f) + bl["pat"][row[pos]])
                ito.append(pos)
                value.append(a.data)
            bl.update(
                src=np.concatenate(ifrom).astype(np.int32),
                dst=np.concatenate(ito),
                v=np.concatenate(value),
            )
            print("block", mask, bl["parity"], n, len(row), len(bl["src"]), flush=True)
        with outpath.with_suffix(".part").open("wb") as fp:
            pickle.dump(blocks, fp, protocol=5)
        outpath.with_suffix(".part").replace(outpath)
        print("seconds", round(time.time() - t, 2), flush=True)
    print("cached", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cache", type=Path)
    ap.add_argument("--parent", type=Path, default=PRE / "bulk-parent.json")
    ap.add_argument("--seed", type=Path, default=PRE / "bulk-search.json.gz")
    a = ap.parse_args()
    build(a.parent, a.seed, a.cache)
