"""Bound all three sides and angles over the full enlarged domains of the charts."""
import argparse
import json
import math
from pathlib import Path

from flint import arb, arb_mat, ctx

from check_chart_tape import ChartTest
from check_windows import outward


def inner(left, right):
    return sum((a * b for a, b in zip(left, right)), arb(0))


def difference(left, right):
    return [a - b for a, b in zip(left, right)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    args = parser.parse_args()
    ctx.prec = 192
    test = ChartTest(args.release)
    worst_squared_side = arb(0)
    least_vertex_dot = None
    max_shift = arb(0)
    for _, index, center, jac, rho, _ in test.charts:
        inverse = arb_mat(jac).inv()
        radius = rho * (1 + arb(4) / 10**10)
        z = []
        for i in range(6):
            width = (sum((abs(inverse[i, j]) for j in range(6)), arb(0)) * radius).upper()
            max_shift = max(max_shift, width)
            z.append(center[i] + (-width).union(width))
        vertices = [[arb(0), arb(0)], [test.distance + z[0], z[1]], [test.px + z[3], test.py + z[4]]]
        for i in range(3):
            a = difference(vertices[(i + 1) % 3], vertices[i])
            b = difference(vertices[(i + 2) % 3], vertices[i])
            side_squared = inner(a, a).upper()
            vertex_dot = inner(a, b).lower()
            if not (side_squared < 4 and vertex_dot > 0):
                raise ArithmeticError(f"Uncertified side or angle at chart {index}, vertex {i}")
            worst_squared_side = max(worst_squared_side, side_squared)
            least_vertex_dot = vertex_dot if least_vertex_dot is None else min(least_vertex_dot, vertex_dot)
    source = json.loads((args.release / "runs" / "charts_w030c.json").read_text())
    active = [row for row in source if row["ok"]]
    gradient_lower = min(outward(row["w_min"], -math.inf) for row in active)
    curvature_lower = min(outward(row["B2"], -math.inf) for row in active)
    if not (gradient_lower > arb(17)/100000 and curvature_lower > arb(13)/1000):
        raise ArithmeticError("Uniform coefficients exceed the deposited lower bounds")
    print(json.dumps({
        "chart_count": len(test.charts),
        "cube_radius_factor": "1 + 4/10^10",
        "max_chart_coordinate_displacement_upper": str(max_shift),
        "max_edge_upper": str(worst_squared_side.sqrt().upper()),
        "min_vertex_dot_lower": str(least_vertex_dot),
        "all_edges_strictly_below_two": True,
        "all_angles_strictly_acute": True,
        "deposited_contact_gradient_lower_after_widening": str(gradient_lower),
        "deposited_contact_curve_curvature_lower_after_widening": str(curvature_lower),
        "local_excess_coefficients_conditional_on_chart_bounds": ["17/100000","13/2000"],
    }, indent=2))


if __name__ == "__main__":
    main()
