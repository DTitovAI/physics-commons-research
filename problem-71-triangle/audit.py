"""Run the orbit-based integer check using standard Python and a C++17 compiler."""

import json, sys, subprocess, tempfile
from pathlib import Path
from fractions import Fraction as Q
from itertools import product


def audit(name):
    inp = json.loads(Path(name).read_text())

    def ints(row, n):
        if len(row) != n or any(type(x) is not int for x in row):
            raise ValueError("invalid vector")
        return " ".join(map(str, row))

    lines = [ints(inp[t], 4096) for t in ["pair", "star"]]
    if any(str(int(c)) != c or not 0 <= int(c) < 256 for c in inp["conditional"]):
        raise ValueError("invalid index")
    for block, t in [(inp["two"], 1024)] + [
        (inp["conditional"].get(str(c), []), 256) for c in range(256)
    ]:
        lines.append(str(len(block)))
        lines.extend(ints(row, t) for row in block)
    with tempfile.TemporaryDirectory() as d:
        exe = str(Path(d) / "audit")
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                exe,
            ],
            check=True,
        )
        results = subprocess.check_output(
            [exe], input=("\n".join(lines) + "\n").encode()
        )
    minimum, orbits, event, ties, visited = map(int, results.split())
    if visited != 4**12 or orbits != 15418:
        raise AssertionError("coverage")
    # Derive the three per-event probabilities by conditioning on how many replacements occurred.
    # No replacement: original law. A single replacement: average of three pair laws /4.
    # Two or three replacements: uniform triple.
    t = Q(inp["replacement"])
    if not 0 <= t <= 1:
        raise ValueError(t)
    u = 1 - t
    base = [Q(i, 256) for i in [25, 1, 5]]
    # p0(a,a)=28/256, p0(a,b)=12/256 for a != b.
    q = [
        u**3 * h
        + t * u**2 * (n * 28 + (3 - n) * 12) / 1024
        + (3 * t**2 * u + t**3) / 64
        for h, n in zip(base, [3, 1, 0])
    ]

    def cl(x):
        return len({x % 4, x // 4 % 4, x // 16}) - 1

    table = [[0] * 3 for _ in range(3)]
    for k, v in enumerate(inp["pair"]):
        table[cl(k % 64)][cl(k // 64)] += v

    def margin(probs):
        return Q(minimum, 4608) - sum(
            table[i][j] * probs[i] * probs[j] for i, j in product(range(3), repeat=2)
        )

    gap = margin(q)

    # Affine white noise measured from the EJM distribution. Check both endpoints
    # and the middle Bernstein coefficient, so the entire interval is certified.
    def white(w):
        return margin([(1 - w) * h + w / 64 for h in base])

    w = Q(sys.argv[2]) if len(sys.argv) > 2 else Q(0)
    if not 0 <= w <= 1:
        raise ValueError(w)
    coeff = [white(Q(0)), 2 * white(w / 2) - (white(Q(0)) + white(w)) / 2, white(w)]
    positive = gap > 0 and min(coeff) > 0
    print(
        json.dumps(
            dict(
                positive=positive,
                minimum_integer=minimum,
                orbits=orbits,
                assignments=visited,
                minimizing_event_little_endian="".join(
                    str(event >> 2 * j & 3) for j in range(12)
                ),
                ties=ties,
                quadratic_form=table,
                replacement=str(t),
                exact_margin=str(gap),
                white_max=str(w),
                bernstein=list(map(str, coeff)),
            ),
            sort_keys=True,
        )
    )
    if not positive:
        raise SystemExit(1)


if __name__ == "__main__":
    audit(sys.argv[1])
