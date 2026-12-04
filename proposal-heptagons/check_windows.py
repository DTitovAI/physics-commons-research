"""Check the enlarged contact-parameter windows in Marshall v1.0.1 for issue 96.

Run with Python 3.12 and python-flint 0.9.0. Supply the release ZIP from
https://doi.org/10.5281/zenodo.24451168. The estimates use the deposited
chart data and the release's two-ULP enclosure of the exact derivatives.
The original chart generation, geometric reduction and sweep need separate checks.
"""

import argparse
import hashlib
import json
import math
from zipfile import ZipFile

from flint import arb, arb_mat, ctx


CHART_SHA256 = "3237cf5447489b47a73584b16fde632ca76b510c3290214ae206351c7256f8f1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def outward(value, direction):
    return arb(math.nextafter(math.nextafter(value, direction), direction))


def norm_inf(matrix):
    return max(sum((abs(matrix[i, j]).upper() for j in range(matrix.ncols())),
                   arb(0)).upper() for i in range(matrix.nrows()))


def certify_chart(row, guard):
    midpoint = arb_mat(6, 6)
    widened = arb_mat(6, 6)
    for i in range(6):
        for j in range(6):
            lo, hi = row["Jlo"][i][j], row["Jhi"][i][j]
            require(lo <= hi, "reversed derivative endpoints")
            midpoint[i, j] = (arb(lo) + arb(hi)) / 2
            widened[i, j] = outward(lo, -math.inf).union(outward(hi, math.inf))

    rho, eta = arb(row["rho"]), arb(row["eta"])
    require(0 < eta <= rho, "invalid nominal window")
    # Passing all six interval row tests implies |midpoint (z-zc)|_inf <= rho.
    # This product bounds each row's error, including the parameter row.
    error = rho * norm_inf((widened - midpoint) * midpoint.inv())
    require(error < guard, "uniform parameter guard exceeded")

    radius = rho * (1 + arb(4) / 10**10)
    # Read the binary64 panel geometry exactly as constructed by local_tube_arb.py.
    step = 2 * row["rho"] / 2
    left, right = [arb(-row["rho"] + step * (i + 0.5)) for i in (0, 1)]
    panel_radius = arb(step / 2 * (1 + 1e-9))
    require(left - panel_radius <= -radius and right + panel_radius >= radius
            and left + panel_radius >= right - panel_radius, "chart panels leave a gap")
    require(rho + guard < radius, "excluded box can leave the enlarged cube")
    q = outward(row["q"], math.inf)
    off = outward(row["off"], math.inf)
    require(q < 1 and outward(row["hp"], math.inf) < 0
            and outward(row["w_min"], -math.inf) > 0
            and outward(row["B2"], -math.inf) > 0, "invalid signed chart bound")
    # This suffices for every (t*g(z),s), 0 <= t <= 1, at every covered s.
    reach = (1 - q) * radius
    require(eta + guard < reach and eta + off < reach, "inverse target out of reach")
    return {"matrix": widened, "inverse": widened.inv(), "eta": eta, "rho": rho,
            "center": arb_mat([[arb(x)] for x in row["zc"]]), "offset": off / (1 - q)}


def certify_adjacent(previous, current):
    # The common parameter s* = v.z_current lies in both windows.
    delta = current["center"] - previous["center"]
    displacement = previous["matrix"] * delta
    require(abs(displacement[5, 0]) < previous["eta"], "centre outside previous window")
    # The inverse image of (0,s*) in the new chart lies strictly in the previous
    # cube. Its displacement from the new centre is at most off/(1-q) there.
    distance = norm_inf(displacement)
    distance += norm_inf(previous["matrix"] * current["inverse"]) * current["offset"]
    require(distance < previous["rho"], "shared inverse point outside previous cube")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    args = parser.parse_args()
    ctx.prec = 200
    with ZipFile(args.archive) as archive:
        (entry,) = [name for name in archive.namelist() if name.endswith("/runs/charts_w030c.json")]
        raw = archive.read(entry)
    require(hashlib.sha256(raw).hexdigest() == CHART_SHA256, "unexpected chart file")
    rows = [row for row in json.loads(raw) if row["ok"]]
    require(len(rows) == 1530 and rows[0]["s_c"] == 0 and rows[0]["zc"] == [0] * 6,
            "unexpected central chart or count")
    guard = arb(1) / 10**15
    charts = [certify_chart(row, guard) for row in rows]
    pairs = 0
    for sign in (1, -1):
        previous = charts[0]
        for row, current in zip(rows[1:], charts[1:]):
            if sign * row["s_c"] > 0:
                certify_adjacent(previous, current)
                previous = current
                pairs += 1
    require(pairs == 1529, "missed an adjacent pair")
    print(f"{len(rows)} enlarged windows, {pairs} links to the central chart; parameter guard 1e-15.")


if __name__ == "__main__":
    main()
