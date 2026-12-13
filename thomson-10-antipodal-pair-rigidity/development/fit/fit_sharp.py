import sys, json
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.linalg import qr
from sharp_axis import blocks

mp.mp.dps = 90
root = Path(__file__).resolve().parent


def fit(tag):
    src = json.loads((root / ("sharp-" + tag + ".json")).read_text())
    bs = blocks(src["D"], src["K"])
    m = mp.mpf("0.59")

    def energy(v):
        return (
            mp.mpf(".5")
            + 2 * (1 + 2 * mp.sqrt(2)) / v
            + 8 * mp.sqrt(1 + v) / v
            + sum(8 / mp.sqrt(4 - (2 + s * mp.sqrt(2)) * v * v) for s in (-1, 1))
        )

    v = mp.findroot(lambda x: mp.diff(energy, x), (".90", ".92"))
    h = mp.mpf(mp.nstr(mp.sqrt(1 - v * v), 47))
    E = energy(v)
    g = (E - mp.mpf(".5")) / 28

    def cheb(x, n):
        p = [mp.mpf(1), x]
        for _ in range(2, n + 1):
            p.append(2 * x * p[-1] - p[-2])
        return p

    def eq(z, w, c):
        za, wa, cs = cheb(z / m, src["D"]), cheb(w / m, src["D"]), cheb(c, src["K"])
        out = []
        for k, q, van, ids in bs:
            az = (z * z - h * h) / m**2 if van else 1
            aw = (w * w - h * h) / m**2 if van else 1
            for ix, i in enumerate(ids):
                for j in ids[ix:]:
                    d = 1 if i == j else 2
                    e = za[i] * wa[j] if i == j else za[i] * wa[j] + za[j] * wa[i]
                    out.append(
                        cs[k] * az * aw * e
                        + mp.mpf(d)
                        / 14
                        * (za[i] * za[j] * az**2 + wa[i] * wa[j] * aw**2)
                    )
        t = z * w + mp.sqrt((1 - z * z) * (1 - w * w)) * c
        f = lambda t: 1 / mp.sqrt(2 - 2 * t)
        return out + [f(t) + (f(z) + f(-z) + f(w) + f(-w)) / 7 - g]

    ct = [
        (h, h, -1),
        (h, h, mp.mpf(0)),
        (h, -h, 1 / mp.sqrt(2)),
        (h, -h, -1 / mp.sqrt(2)),
    ]
    rows = [eq(*x) for x in ct]
    for ix, x in enumerate(ct):
        for j in [0] if ix == 0 else [0, 2]:
            y = list(x)
            y[j] += mp.mpc(0, "1e-34")
            t = eq(*y)
            rows.append([mp.im(v) / mp.mpf("1e-34") for v in t])
    f = np.array([[float(v) for v in row[:-1]] for row in rows])
    _, R, ir = qr(f.T, pivoting=True)
    rank = sum(abs(np.diag(R)) > 1e-8)
    ir = ir[:rank]
    _, _, ic = qr(f[ir, :], pivoting=True)
    ic = ic[:rank]
    x = mp.matrix(
        [
            mp.mpf(str(b[i][j]))
            for b in src["grams"]
            for i in range(len(b))
            for j in range(i, len(b))
        ]
    )
    AA = mp.matrix([rows[i][:-1] for i in ir])
    A = mp.matrix([[rows[i][j] for j in ic] for i in ir])
    yy = mp.matrix([rows[i][-1] for i in ir])
    dx = mp.lu_solve(A, yy - AA * x)
    for j, s in zip(ic, dx):
        x[int(j)] += s
    print(
        "rank",
        rank,
        "constraint residual",
        mp.nstr(
            max(abs(sum(a * b for a, b in zip(row, x)) - row[-1]) for row in rows), 6
        ),
        "adjustment",
        float(max(abs(v) for v in dx)),
    )
    it = iter(x)
    grams = []
    mins = []
    for k, q, van, ids in bs:
        n = len(ids)
        b = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                b[i][j] = b[j][i] = mp.nstr(next(it), 46)
        grams.append(b)
        mins.append(np.linalg.eigvalsh(np.array(b, dtype=float)).min())
    x0 = h / (1 + mp.sqrt(1 - h * h))
    u0 = x0 * x0
    s0 = mp.sqrt(1 + u0)
    print("min PSD ev", min(mins), "true E", mp.nstr(E, 55), "h", mp.nstr(h, 50))
    record = dict(
        D=src["D"],
        K=src["K"],
        m="0.59",
        h=mp.nstr(h, 47),
        ref_g=mp.nstr(g, 48),
        g=mp.nstr(g - mp.mpf("1e-22"), 49),
        eta="0.01",
        grams=grams,
    )
    (root / f"polynomial-{tag}.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    fit(sys.argv[1])
