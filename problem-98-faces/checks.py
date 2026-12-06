"""Finite arithmetic checks for the geometry, phase filter, local current and constants."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json, argparse

ROOT = Path(__file__).resolve().parent
G, H = F(63, 100), F(9, 100)
A, B, E = F(27, 50000), F(5, 32), F(9, 25000)


def check_box(size):
    def wrap(p):
        return tuple(x % L for x, L in zip(p, size, strict=True))

    def shift(p, i, j, k):
        x, y, z = p
        return wrap((x + i + j, y - i + j, z + k))

    anchors = [p for p in product(*map(range, size)) if (p[0] - p[1]) % 2 == 0]
    incoming = Counter()
    sites = {}
    tips = {}
    for p in anchors:
        x, y, z = p
        s = (x + z) % 2
        for pt in (wrap((x + s, y, z)), wrap((x + 1 - s, y + 1, z))):
            assert pt not in sites
            sites[pt] = p
        tips[p] = [wrap((x + 1 - s, y, z)), wrap((x + s, y + 1, z))]
    cn = Counter()
    visits = Counter()
    centres = Counter()
    supports = set()
    for p in anchors:
        seen = {sites[t] for t in tips[p]}
        assert len(seen) == 2 and p not in seen
        incoming.update(seen)
        visits.update(tips[p])
        for axis, b, k in product((0, 1), (0, 1), (-1, 1)):
            F0 = {shift(p, i, j, 0) for i, j in product(range(2), repeat=2)}
            roof = {
                shift(p, i, j, k)
                for i, j in product(range(2), repeat=2)
                if (i, j)[axis] == b
            }
            S = F0 | roof
            assert len(F0) == 4 and len(roof) == 2 and len(S) == 6
            for q in S:
                assert S <= {shift(q, *w) for w in product((-1, 0, 1), repeat=3)}
            cn.update(S)
            centres[p] += 1
            supports.add(frozenset(S))
    assert all((cn[p], centres[p], incoming[p]) == (48, 8, 2) for p in anchors)
    assert len(visits) == 2 * len(anchors) and set(visits.values()) == {1}
    return len(anchors), len(supports)


def check_local():
    # (T1 - T2)^2 for incoming spins 0 or 1 coupled to total s.
    diff = [
        2 * (a * (a + 1) + b * (b + 1)) - s * (s + 1)
        for a, b in product((0, 1), repeat=2)
        for s in range(abs(a - b), a + b + 1)
    ]
    assert min(diff) == 0 and max(diff) == 8
    assert A / B == F(54, 15625) and E / (2 * G) == F(1, 3500)
    rho = F(1, 2)
    for k in range(49):
        # Independent sign flips at probability 1/4.
        value = sum((-1) ** j * comb(k, j) * 3 ** (k - j) for j in range(k + 1)) * F(
            1, 4**k
        )
        assert value == rho**k
        if k:
            c = (1 - value) / k
            assert 0 < c <= F(1, 2) and c * k == 1 - rho**k
    assert G**2 * (1 + 2 * G + 2 * H) < 1
    assert (125 * 250) ** 2 * 6 < 77000**2
    return dict(
        edge_per_triplet=str(A / B),
        pivotal_pair_product=str((E / (2 * G)) ** 2 / 2),
        max_mark_change=48,
        max_support_dimers=27,
        dephasing_factor=str(rho),
        commutator_prefactor=str(G**2 * (1 + 2 * G + 2 * H)),
        moment_constant=77000,
        variance_coefficient=str(E**2 / (4 * 77000)),
    )


def reports(where):
    results = {}
    for name, lift in (("edge", A), ("coherence", E)):
        r = json.loads((where / name / "proof.json").read_text())
        assert r["full_positivity"] and F(r["coefficient_D"]) == lift
        assert (
            F(r["coupling"]) == G
            and F(r["interlayer"]) == H
            and r["orbit_classes"] == 32
        )
        assert F(r["penalty_per_incidence"]) == (B if name == "edge" else 0)
        assert F(r["coherence"]) == (1 if name == "edge" else F(1, 2))
        assert r["mark"] == 380 and r["total_dimension"] == comb(20, 10) - 2
        assert sorted((v["mask"], v["parity"]) for v in r["blocks"]) == list(
            product(range(8), (-1, 1))
        )
        assert sum(v["dimension"] for v in r["blocks"]) == r["total_dimension"]
        margins = []
        for b in r["blocks"]:
            assert (
                sum(y.get("order", y.get("n")) for y in b["proofs"]) == b["dimension"]
            )
            for d in b["proofs"]:
                if "grid" in d:
                    assert d["positivity_recomputed"] and d["positive_definite"]
                    margins.append(d["min_integer_margin"])
                else:
                    assert d["method"] == "integer_gram"
                    margins.append(d["margin"])
        assert min(margins) > 0
        results[name] = dict(
            blocks=len(r["blocks"]),
            dimension=r["total_dimension"],
            positive_integer_checks=len(margins),
            all_positive=True,
            min_integer_margin_across_scales=min(margins),
            peak_rss_bytes=r["peak_rss_bytes"],
            elapsed_seconds=r["elapsed_seconds"],
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("--geometry-only", action="store_true")
    p.add_argument("--reports", type=Path, default=ROOT)
    a = p.parse_args()
    z = check_local()
    boxes = list(product((4, 6, 8, 10), repeat=3))
    data = [check_box(L) for L in boxes]
    z.update(
        boxes=len(boxes),
        anchors=sum(v[0] for v in data),
        labelled_pairs=8 * sum(v[0] for v in data),
        distinct_supports=sum(v[1] for v in data),
    )
    if not a.geometry_only:
        z["archived_reports"] = reports(a.reports)
    print(json.dumps(z, indent=2))
    a.output.write_text(json.dumps(z, indent=2) + "\n")
