"""Check rational certificates for energy witnesses on layers of the dimer stack."""
from argparse import ArgumentParser
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse

from vertical import verify_vertical

HERE = Path(__file__).resolve().parent
for directory in (HERE.parent / "problem-98-mixed", HERE.parents[1] / "research-2026-12-05" / "problem-98-mixed"):
    target = directory / "verify_mixed.py"
    if target.is_file():
        assert sha256(target.read_bytes()).hexdigest() == "7a428068d9f7441408419177fe5168e5458f6b0c3c12acbae95692d144203b04"
        sys.path.insert(0, str(directory))
        break
from verify_mixed import gram_check

A = Fraction(1743, 2000)
G = Fraction(63, 100)
H = Fraction(9, 100)
DEN = 10_000_000
DIR = ((1, 0), (-1, 0), (0, 1), (0, -1))


@lru_cache(maxsize=None)
def canonical(k, edges):
    return min(tuple(sorted((p[i], p[j]) for i, j in edges)) for p in permutations(range(k)))


def graph_types():
    shapes = {((0, 0),)}
    graphs = {}
    for k in range(1, 7):
        kinds = set()
        for shape in shapes:
            index = {p: i for i, p in enumerate(shape)}
            for z in range(2):
                arrows = []
                for i, (u, v) in enumerate(shape):
                    vertical = (u + v + z) % 2
                    for sign in (-1, 1):
                        target = (u + sign * (1 - vertical), v + sign * vertical)
                        if target in index:
                            arrows.append((i, index[target]))
                kinds.add(canonical(k, tuple(sorted(arrows))))
        graphs[k] = kinds
        assert len(shapes) == (1, 2, 6, 19, 63, 216)[k - 1]
        assert len(kinds) == (1, 1, 3, 7, 19, 53)[k - 1]
        if k < 6:
            larger = set()
            for shape in shapes:
                for u, v in shape:
                    for du, dv in DIR:
                        point = (u + du, v + dv)
                        if point not in shape:
                            extended = (*shape, point)
                            x = min(p[0] for p in extended)
                            y = min(p[1] for p in extended)
                            larger.add(tuple(sorted((a - x, b - y) for a, b in extended)))
            shapes = larger

    return graphs


@lru_cache(maxsize=64)
def sector_basis(k, m):
    states = np.asarray(sorted(sum(1 << j for j in chosen) for chosen in combinations(range(2 * k), m)), dtype=np.int32)
    cols = np.arange(len(states))
    ident = sparse.eye(len(states), dtype=np.int64, format="csr")
    return states, cols, ident


def sector_operators(k, arcs, m):
    states, indices, ident = sector_basis(k, m)

    def swap(i, j):
        flip = ((states >> i) ^ (states >> j)) & 1
        image = states ^ (flip * ((1 << i) + (1 << j)))
        rows = np.searchsorted(states, image)
        assert np.array_equal(states[rows], image)
        return sparse.csr_matrix((np.ones(len(states), dtype=np.int64), (rows, indices)), shape=ident.shape)

    pairs = [ident + swap(2*i, 2*i + 1) for i in range(k)]
    ops = [2*q for q in pairs]  # Four times each onsite triplet projection.
    occupied_tips = [0] * k
    for i, j in arcs:
        t = 2*j + occupied_tips[j]
        occupied_tips[j] += 1
        assert occupied_tips[j] <= 2
        ops.append(2 * (swap(2*i, t) + swap(2*i + 1, t) - ident))
    ops.extend((pairs[i] @ pairs[j]).tocsr() for i, j in arcs)  # Four times Q_i Q_j.
    z = [((states >> (2*i)) & 1) + ((states >> (2*i + 1)) & 1) - 1 for i in range(k)]
    singlets = np.ones(len(states), dtype=np.int64)
    for i in range(k):
        code = (states >> (2*i)) & 3
        singlets *= np.select([code == 1, code == 2], [1, -1], default=0)
    assert singlets @ singlets == ((1 << k) if m == k else 0)
    return ops, z, singlets


def verify_graph(k, arcs, item):
    degrees = [sum(i == v for i, j in arcs) for v in range(k)]
    assert all(0 <= x <= 2 for x in degrees)
    if max(degrees) <= 1:
        assert item["method"] == "one-internal-outgoing"
        assert A > G and (2*A/G - 1)**2 > 3
        return {"method": item["method"], "blocks": 0}

    assert item["method"] == "allocation"
    fields = [i for i, count in enumerate(degrees) if count < 2]
    rows = item["numerators"]
    assert len(rows) == len(fields) > 0
    assert all(len(r) == k + 2*len(arcs) and all(type(x) is int and abs(x) <= 2*DEN for x in r) for r in rows)
    totals = [int(A*DEN)]*k + [int(G*DEN)]*len(arcs) + [0]*len(arcs)
    assert list(map(sum, zip(*rows))) == totals
    margins, dimensions = [], []
    for m in range(2*k + 1):
        ops, z, singlets = sector_operators(k, arcs, m)
        singlet_column = sparse.csr_matrix(singlets[:, None])
        shift = ((4*DEN) // (1 << k)) * (singlet_column @ singlet_column.T)
        assert (4*DEN) % (1 << k) == 0
        for source, weights in zip(fields, rows, strict=True):
            magnetic = 2*int(G*DEN)*(2 - degrees[source])
            mat = sparse.diags(-magnetic*z[source].astype(np.int64), dtype=np.int64, format="csr")
            for numerator, op in zip(weights, ops, strict=True):
                if numerator:
                    mat += numerator*op
            assert (mat - mat.T).nnz == 0 and not np.any(mat @ singlets)
            mat = (mat + shift).tocsr()
            mat.eliminate_zeros()
            # Roundoff may propose a Cholesky factor. Only integer residuals decide acceptance.
            result = gram_check(mat)
            assert result["margin"] >= 0
            margins.append(int(result["margin"]))
            dimensions.append(mat.shape[0])
    assert sum(dimensions) == len(fields)*4**k
    return {"method": item["method"], "fields": len(fields), "blocks": len(dimensions),
            "dimensions_checked": sum(dimensions), "largest_block": max(dimensions),
            "least_integer_margin": min(margins)}


def verify_all(path):
    data = json.loads(path.read_text())
    assert data["denominator"] == DEN
    expected = {(k, e) for k, kinds in graph_types().items() for e in kinds}
    result = []
    for item in data["graphs"]:
        k = item["size"]
        arcs = tuple(tuple(e) for e in item["arcs"])
        assert (k, arcs) in expected
        expected.remove((k, arcs))
        result.append({"size": k, "arcs": arcs, **verify_graph(k, arcs, item)})
    assert not expected
    vertical = verify_vertical()
    c = [1 - A - H * Fraction(w["coefficient"]) for w in vertical]
    assert c == [Fraction(7, 10000), Fraction(151, 100000)]
    planar_floor = Fraction(41, 5000)  # Previous standalone planar certificate in #244.
    bad_layer_shares = [x/(1 - A - planar_floor) for x in c]
    assert bad_layer_shares == [Fraction(7, 1203), Fraction(151, 12030)]
    return {"graphs": result, "vertical": vertical, "per_triplet": list(map(str, c)),
            "triplet_share_in_witness_negative_layers": list(map(str, bad_layer_shares)),
            "total_blocks": sum(r["blocks"] for r in result),
            "total_dimensions": sum(r.get("dimensions_checked", 0) for r in result),
            "largest_block": max(r.get("largest_block", 0) for r in result)}


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run the certificate with assertions enabled.")
    report = verify_all(HERE / "weights.json")
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(len(report["graphs"]), "graph types,", report["total_blocks"], "integer matrix checks,", report["per_triplet"])
