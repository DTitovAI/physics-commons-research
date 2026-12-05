"""Exact global verification of three sharp gaps. All arithmetic is integral or rational."""
import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
from math import prod

CASES = {
    "C5": (7167, 3494),
    "D5+": (7061, 3685),
    "F20_2": (6907, 3905),
}
GRID = list(product((-1, 0, 1), repeat=4))
CHARTS = list(product((0, 1), repeat=4))
STABILITY_WINDOW = Q(1, 50000)
PERMS = list(permutations(range(5)))
TRIPLES = []
for axis in range(4):
    stride = 3 ** (3 - axis)
    TRIPLES.append([(i, i + stride, i + 2*stride)
                    for i in range(81) if i // stride % 3 == 0])


def character(case, p):
    a, b = (p[1] - p[0]) % 5, p[0]
    if any(p[i] != (a*i+b) % 5 for i in range(5)):
        return 0
    if case == "C5":
        return int(a == 1)
    if case == "D5+":
        return int(a in (1, 4))
    if case == "F20_2":
        return 1 if a in (1, 4) else -1
    raise ValueError(case)


def vectors(chart, t):
    return [(1, 0)] + [(-u, 1) if s else (1, u) for s, u in zip(chart, t)]


def direct(weights, chart, t):
    v = vectors(chart, t)
    a = [[x*z+y*w for z, w in v] for x, y in v]
    return sum(c*prod(a[i][p[i]] for i in range(5)) for c, p in weights)


def denominator(t):
    return prod(1+u*u for u in t)


def angular_grid(values, axis):
    # Twice the samples of (1+t^2)P' - 2tP at t=-1,0,1.
    result = [0]*81
    for i, j, k in TRIPLES[axis]:
        a, b, c = values[i], values[j], values[k]
        result[i], result[j], result[k] = 2*(4*b-a-c), c-a, 2*(a+c-4*b)
    return result


def bernstein(values):
    # Twice the univariate control points per axis, hence an overall factor of 16.
    result = list(values)
    for axis in range(4):
        for i, j, k in TRIPLES[axis]:
            a, b, c = result[i], result[j], result[k]
            result[i], result[j], result[k] = 2*a, 4*b-a-c, 2*c
    return result


def halves(net, axis):
    left, right = [0]*81, [0]*81
    for i, j, k in TRIPLES[axis]:
        a, b, c = net[i], net[j], net[k]
        center = a + 2*b + c
        left[i], left[j], left[k] = 4*a, 2*(a+b), center
        right[i], right[j], right[k] = center, 2*(b+c), 4*c
    return left, right


def restrict(net, intervals):
    # Reparameterize each univariate Bernstein triple using its quadratic blossom.
    net = list(net)
    for axis, (lo, hi) in enumerate(intervals):
        l, h = (lo+1)/2, (hi+1)/2
        def weights(x, y):
            return ((1-x)*(1-y), x*(1-y)+(1-x)*y, x*y)
        rows = [weights(l, l), weights(l, h), weights(h, h)]
        for i, j, k in TRIPLES[axis]:
            triple = net[i], net[j], net[k]
            net[i], net[j], net[k] = [sum(w*v for w, v in zip(row, triple))
                                       for row in rows]
    return net


def positive_definite(matrix):
    # Exact symmetric positive pivots under Schur complementation.
    a = matrix
    while a:
        if a[0][0] <= 0:
            return False
        a = [[a[i][j] - a[i][0]*a[0][j]/a[0][0] for j in range(1, len(a))]
             for i in range(1, len(a))]
    return True


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def minus(x):
    return -x[1], -x[0]


def times(x, y):
    endpoints = [a*b for a in x for b in y]
    return min(endpoints), max(endpoints)


def divide(x, y):
    if y[0]*y[1] <= 0:
        raise ZeroDivisionError("chart crosses a pole")
    return times(x, (1/y[1], 1/y[0]))


def transport(chart, box, order, target=None):
    one, zero = (Q(1), Q(1)), (Q(0), Q(0))
    v = [(one, zero)] + [(minus(t), one) if s else (one, t)
                          for s, t in zip(chart, box)]
    x, y = v[order[0]]
    new_chart, new_box = [], []
    for j in range(1, 5):
        u, w = v[order[j]]
        dot = plus(times(x, u), times(y, w))
        det = plus(times(x, w), minus(times(y, u)))
        if target is None:
            assert dot[0] == dot[1] and det[0] == det[1]
            s = int(abs(det[0]) > abs(dot[0]))
        else:
            s = target[j-1]
        new_chart.append(s)
        new_box.append(divide(minus(dot), det) if s else divide(det, dot))
    return tuple(new_chart), tuple(new_box)


REF = (0, 1, 1, 0)


def inside(small, large):
    return all(c <= a <= b <= d for (a, b), (c, d) in zip(small, large))


def reference_data(case):
    t, s = [Q(x, 10000) for x in CASES[case]]
    center = (t, s, -s, -t)
    outer = tuple((x-Q(1, 32), x+Q(1, 32)) for x in center)
    return center, outer, orbit_wells(center, outer)


def orbit_wells(center, outer, radius=Q(1,128)):
    wells = defaultdict(list)
    for a in (1, 2, 3, 4):
        for b in range(5):
            order = [(a*i+b) % 5 for i in range(5)]
            inverse = [order.index(i) for i in range(5)]
            chart, image = transport(REF, [(x, x) for x in center], order)
            box = [(l-radius, r+radius) for l, r in image]
            _, back = transport(chart, box, inverse, REF)
            assert all(l < x <= y < r for (x,y),(l,r) in zip(back, outer)), "well must map inside"
            assert all(-1 < l < r < 1 for l, r in box)
            wells[chart].append(tuple(box))
    all_wells = [(chart, box) for chart, entries in wells.items() for box in entries]
    assert len(all_wells) == 20
    for i, (chart, box) in enumerate(all_wells):
        for other, second in all_wells[:i]:
            assert chart != other or any(r < c or d < l for (l, r), (c, d) in zip(box, second))
    return wells


def check_convex(values, outer, curvature=Q(1,2)):
    grads = [angular_grid(values, i) for i in range(4)]
    nets = {}
    for i in range(4):
        for j in range(i, 4):
            a, b = angular_grid(grads[i], j), angular_grid(grads[j], i)
            assert a == b
            if i == j:
                # angular_grid twice gives 16 D times the doubled-angle Hessian.
                a = [x-16*curvature*denominator(t) for x, t in zip(a, GRID)]
            nets[i, j] = restrict(bernstein(a), outer)
    for index in range(81):
        h = [[nets[min(i,j), max(i,j)][index] for j in range(4)] for i in range(4)]
        assert positive_definite(h), "local convexity certificate failed"


def verify_chart(chart, gaps, bound, wells, depth_limit=64):
    diff = [bound.denominator*g-bound.numerator*denominator(t) for g, t in zip(gaps, GRID)]
    root = bernstein(diff)
    counts = Counter()
    deepest = 0
    # Fixed integer grid for cheap exact box/well comparisons.
    grid = 1 << (depth_limit//4+1)
    allowed = [tuple((-((-l.numerator*grid)//l.denominator), (r.numerator*grid)//r.denominator)
                     for l, r in box) for box in wells]
    stack = [(root, ((-grid, grid),)*4, 0, allowed)]
    while stack:
        net, box, depth, targets = stack.pop()
        deepest = max(depth, deepest)
        if min(net) > 0:
            counts["above"] += 1
            continue
        if any(inside(box, target) for target in targets):
            counts["well"] += 1
            continue
        if depth >= depth_limit:
            raise RuntimeError(("unresolved box", chart, box, grid))
        axis = depth % 4
        l, r = box[axis]
        assert (l+r) % 2 == 0
        mid = (l+r)//2
        pieces = halves(net, axis)
        for side, interval in enumerate(((l, mid), (mid, r))):
            child = box[:axis]+(interval,)+box[axis+1:]
            remaining = [t for t in targets if interval[0] <= t[axis][1] and t[axis][0] <= interval[1]]
            stack.append((pieces[side], child, depth+1, remaining))
    return {**counts, "depth": deepest}


def verify(case):
    weights = [(1-character(case, p), p) for p in PERMS if character(case,p) != 1]
    center, outer, wells = reference_data(case)
    witness = direct(weights, REF, center)/denominator(center)
    bound = Q(-((-witness.numerator*10**6)//witness.denominator), 10**6)
    bound += STABILITY_WINDOW
    assert bound >= witness + STABILITY_WINDOW
    totals = Counter()
    deepest = 0
    chart_counts = {}
    for chart in CHARTS:
        gaps = [direct(weights, chart, t) for t in GRID]
        if chart == REF:
            check_convex(gaps, outer)
        c = verify_chart(chart, gaps, bound, wells[chart])
        chart_counts[''.join(map(str,chart))] = c
        deepest = max(deepest, c["depth"])
        totals.update({k:v for k,v in c.items() if k != "depth"})
    return {"case":case, "witness":str(witness), "upper_for_exclusion":str(bound),
            "hessian_lower_bound":"1/2", "near_optimal_window":str(STABILITY_WINDOW),
            "convex_control_matrices":81, "orbit_centers":20, "terminals":dict(totals),
            "maximum_depth":deepest, "charts":chart_counts}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cases", nargs="*", default=list(CASES))
    args = parser.parse_args()
    for name in args.cases:
        print(json.dumps(verify(name),sort_keys=True),flush=True)
