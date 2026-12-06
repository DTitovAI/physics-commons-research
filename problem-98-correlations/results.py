"""Match archived evidence and reproduce the scalar implications in exact arithmetic.

This quick summary reads existing reports. Use replay.py to recompute positivity.
"""

import hashlib, json
from pathlib import Path
from fractions import Fraction as F
from math import ceil
from itertools import product

HERE = Path(__file__).resolve().parent
CASES = {
    "bulk": (16, 184754),
    "plane": (4, 12869),
    "side": (8, 48619),
    "damped": (8, 48619),
    "nine": (16, 184754),
    "paired": (16, 184755),
    "energy": (16, 184754),
}


def read(p):
    return json.loads(p.read_text())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def audit(name, folder, report):
    cfg = folder / "bulk.json"
    spec = read(cfg)
    parent = folder / spec["parent"]
    assert spec["parent_sha256"] == digest(parent)
    assert (
        report["certificate_sha256"] == digest(cfg)
        and report["full_positivity"] is True
    )
    for key in (
        "coupling",
        "interlayer",
        "per_dimer_lift",
        "per_square_penalty",
        "constant_lift",
        "damping",
    ):
        default = "9/100" if key == "interlayer" else "0"
        assert F(spec.get(key, default)) == F(report.get(key, default))
    assert not spec["square_masks"] and not F(spec["per_square_penalty"])
    assert report["periodic_support"]["minimum_even_sides"] == [4, 4, 4]
    parts = report["blocks"]
    blocks, dim = CASES[name]
    assert len(parts) == blocks
    assert {(b["mask"], b["parity"]) for b in parts} == set(
        product(range(blocks // 2), (1, -1))
    )
    assert dim == report["total_dimension"] == sum(b["dimension"] for b in parts)
    for b in parts:
        assert b["dimension"] == sum(p.get("order", p.get("n")) for p in b["proofs"])
        for p in b["proofs"]:
            assert p.get("min_integer_margin", p.get("margin", 0)) > 0
            assert p.get("positivity_recomputed", True) and p.get(
                "positive_definite", True
            )
        for k in ("sha256", "sector_sha256"):
            assert len(bytes.fromhex(b[k])) == 32
    f = sum(len(a) == 2 for a in spec["groups"])
    assert len(read(parent)["points"]) == f
    return tuple(
        map(
            F,
            (
                spec["coupling"],
                spec["interlayer"],
                F(spec["per_dimer_lift"]) * f,
                spec.get("damping", "1"),
                spec["constant_lift"],
            ),
        )
    )


def floor6(q):
    return F(ceil(q * 10**6) - 1, 10**6)


def derive(records):
    t, h, sigma, r, c = records["bulk"]
    assert h == F(9, 100) and r == 1 and c == 0 and sigma > 0
    d = 1 - 3 * h / 2
    end = t * d / (d + sigma)
    g = floor6(end)
    gap = d - g * (d + sigma) / t
    assert gap > 0 and g > F("0.613347")
    out = dict(g_endpoint=end, g_proved=g, gap_coefficient=gap)
    plan, h0, s0, r0, c0 = records["plane"]
    assert h0 == 0 and r0 == 1 and c0 == 0 and s0 > 0
    G = F(63, 100)
    gp = plan / (1 + s0)
    out.update(
        planar_endpoint=gp, planar_proved=floor6(gp), planar_gap_at_target_g=1 - G / gp
    )
    assert gp > F(350, 551)
    for name in ["side", "paired"]:
        if name not in records:
            continue
        t1, h1, s1, r1, c1 = records[name]
        assert r1 == 1 and c1 == 0 and 0 < h1 < h and t1 > 0
        # Dividing by (1+s1) gives an ordinary point of the stability region.
        g1, hy = t1 / (1 + s1), h1 / (1 + s1)
        assert end < G < gp and 0 < hy < h
        if g1 > G:
            # Take a convex combination with the proved endpoint at h=9/100.
            u = (G - end) / (g1 - end)
            edge = u * hy + (1 - u) * h
            assert 0 < u < 1 and u * g1 + (1 - u) * end == G
            other = "bulk"
        else:
            u = (gp - G) / (gp - g1)
            edge = u * hy
            assert 0 < u <= 1 and u * g1 + (1 - u) * gp == G
            other = "plane"
        safe = floor6(edge)
        coef = (1 - safe / edge) * (1 - G / gp)
        assert 0 < safe < edge and coef > 0
        out[name] = dict(
            normalized_g=g1,
            normalized_h=hy,
            h_endpoint=edge,
            h_proved=safe,
            gap_at_rounded_h=coef,
            mixed_weight=u,
            other_endpoint=other,
        )
    assert out["paired"]["h_proved"] > out["side"]["h_proved"] > F("0.026022")
    g3, h3, s3, r3, delta = records["energy"]
    assert (g3, h3, s3, r3) == (G, h, 0, 1) and 0 < delta / 2 < F(1, 105)
    out["energy"] = dict(
        lift_per_dimer=delta,
        lower_per_spin=-F(3, 8) - delta / 2,
        upper_per_spin=-F(3, 8),
        maximum_gain_per_spin=delta / 2,
        proportional_reduction=1 - 105 * delta / 2,
    )
    for name, p, k in [("damped", F(7, 10), 7), ("nine", F(2, 3), 9)]:
        g2, h2, s2, rho, shift = records[name]
        assert (
            (g2, h2, shift) == (G, h, 0)
            and 0 < -s2 < 1 - h - F(5, 4) * G
            and 0 < rho < 1
        )
        assert 4 * p * (1 - p) < rho * rho
        # cos^2(pi/8)=(2+sqrt(2))/4. cos^2(pi/10)=(5+sqrt(5))/8.
        m, n, z = (4, 2, 2) if k == 7 else (8, 5, 5)
        assert m * rho**2 > n and (m * rho**2 - n) ** 2 > z
        out[name] = dict(
            damping=rho,
            triplet_gap=-s2,
            independent_set_threshold=p,
            asymptotic_run_length=k,
        )
    a = G / g - 1
    b = h - out["paired"]["h_proved"]
    c = a * b / (b + h * a)
    lim = F(113, 5000)
    assert 0 < c < lim
    up = F(7, 96)
    rho = up + (1 - up) * out["nine"]["damping"]
    kappa = (1 - up) * out["nine"]["triplet_gap"] - up * lim
    p = F(81, 125)
    assert rho == F(1911, 2000) and kappa == F(1, 48000)
    assert 4 * p * (1 - p) < rho**2
    assert (1 - rho) / 2 == F(89, 4000) and 1 - rho**2 < F(59, 200) ** 2
    out["interpolation"] = dict(
        target_penalty_per_triplet=c,
        damping=rho,
        triplet_gap=kappa,
        phase_flip_probability=(1 - rho) / 2,
        independent_set_threshold=p,
        asymptotic_single_imbalance_share_strict_upper=F(59, 200),
    )
    return out


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    rec = {}
    for name in CASES:
        p = HERE / name
        rec[name] = audit(name, p, read(p / "proof.json"))
    control = read(HERE / "bulk" / "official-bulk.json")
    assert control["checked_compact_file_sha256"] == digest(HERE / "bulk" / "bulk.json")
    assert (
        not control["benchmark_verdict"]["valid"]
        and "8 MiB" in control["benchmark_verdict"]["message"]
    )
    assert control["small_control"]["valid"] and F(
        control["small_control"]["g_exact"]
    ) == F("0.567661")
    print(
        json.dumps(
            dict(
                positivity_recomputed_by_this_command=False,
                archived_blocks=sum(a for a, b in CASES.values()),
                bounds=derive(rec),
            ),
            default=str,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
