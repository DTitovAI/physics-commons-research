"""Exact witness, linear-program dual, and independent CHSH identity checks."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
SETTINGS = tuple(product(range(3), repeat=2))
WEIGHTS = (1, 1, 1, 1, 1, -1, 1, -1, 0)
MIN_OBJECTIVE = (0, 2, 1, 0, 1, 0, 0) + tuple(-v for v in WEIGHTS)


def coordinates(raw):
    table = [tuple(map(Q, row)) for row in raw]
    assert len(table) == 9 and all(len(row) == 4 and min(row) >= 0 for row in table)
    masses = {sum(row) for row in table}
    assert len(masses) == 1
    a = [sum(table[3*x][:2]) for x in range(3)]
    b = [table[y][0] + table[y][2] for y in range(3)]
    for (x, y), row in zip(SETTINGS, table):
        assert sum(row[:2]) == a[x] and row[0] + row[2] == b[y]
    return (masses.pop(), *a, *b, *(row[0] for row in table))


def outcomes(v, x, y):
    w, a, b, q = v[0], v[1+x], v[4+y], v[7+3*x+y]
    return (q, a-q, b-q, w-a-b+q)


def correlation(v, x, y):
    p00, p01, p10, p11 = outcomes(v, x, y)
    return p00 - p01 - p10 + p11


def chsh(v, rows, cols, signs):
    return sum(s*correlation(v, x, y) for s, (x, y) in zip(signs, product(rows, cols)))


def bell(v):
    return -sum(k*z for k, z in zip(MIN_OBJECTIVE, v))


def check_postquantum_obstruction(v):
    a, b = v[1:4], v[4:7]
    q = [v[7+3*i:10+3*i] for i in range(3)]
    assert a[0]+b[2]-2*q[0][2] == 0
    assert a[2]+b[1] == 1 and q[2][1] == 0
    assert q[1][2] == 0 and a[0] == q[0][1] and a[1] == q[1][1]
    bessel = sum(q[i][0]**2/a[i] for i in range(3))
    assert bessel == 1 and b[0] == Q(2,3)
    return str(bessel - b[0])


def check_witness():
    data = json.loads((HERE / "submission/witness.json").read_text())
    v = coordinates(data["behavior"])
    assert v[0] == 1 and bell(v) == Q(1, 3)
    assert len(data["extensions"]) == 9
    strategies = (("011","000"), ("110","011"), ("111","101"), ("101","001"))
    selection = (0,1,0,2,3,3,2,1,0)
    pieces = 0
    for (x,y), ensemble in zip(SETTINGS, data["extensions"]):
        components = [coordinates(raw) for raw in ensemble]
        assert tuple(map(sum, zip(*components))) == v
        ax, by = strategies[selection[3*x+y]]
        det = next(t for t in components if t[0] == Q(1,3))
        for i,j in SETTINGS:
            assert outcomes(det,i,j)[2*int(ax[i])+int(by[j])] == Q(1,3)
        for t in components:
            assert t[0] > 0
            p00, p01, p10, p11 = outcomes(t, x, y)
            assert p00*p11 == p01*p10
            pieces += 1
    values = [chsh(v, rows, cols, signs)
              for rows in combinations(range(3), 2) for cols in combinations(range(3), 2)
              for signs in product((-1,1), repeat=4) if signs.count(-1) % 2]
    assert len(values) == 72 and max(values) == 2
    return {"bell_value": str(bell(v)), "product_components": pieces,
            "chsh_expressions": len(values), "maximum_chsh": str(max(values)),
            "quantum_Bessel_contradiction_margin":check_postquantum_obstruction(v)}


def outer_program():
    # All coordinates are nonnegative. Index zero in each block is its mass.
    eq = [{0: 1}]
    ub = []
    half = Q(1,2)
    cells = list(product((0, half), repeat=2))
    for z, (x, y) in enumerate(SETTINGS):
        offsets = [16 * (1 + 4*z + cell) for cell in range(4)]
        for k in range(16):
            eq.append({k:-1, **{o+k:1 for o in offsets}})
        for o, (f, g) in zip(offsets, cells):
            F, G = f+half, g+half
            X, Y, Z = o+1+x, o+4+y, o+7+z
            ub.extend((
                {o:f, X:-1}, {o:-F, X:1}, {o:g, Y:-1}, {o:-G, Y:1},
                {Z:-1, X:g, Y:f, o:-f*g}, {Z:-1, X:G, Y:F, o:-F*G},
                {Z:1, X:-g, Y:-F, o:F*g}, {Z:1, X:-G, Y:-f, o:f*G},
            ))
            for i, j in SETTINGS:
                A, B, joint = o+1+i, o+4+j, o+7+3*i+j
                ub.extend(({joint:1,A:-1}, {joint:1,B:-1}, {joint:-1,A:1,B:1,o:-1}))
    return eq, ub


def check_dual():
    eq, ub = outer_program()
    assert (len(eq), len(ub)) == (145, 1260)
    multipliers = json.loads((HERE / "dual.json").read_text())
    residual = [Q(c) for c in MIN_OBJECTIVE] + [Q(0)]*(36*16)
    for name, rows in (("equality", eq), ("upper", ub)):
        seen = set()
        for index, raw in multipliers[name]:
            assert 0 <= index < len(rows) and index not in seen
            seen.add(index)
            weight = Q(raw)
            assert name == "equality" or weight <= 0
            for col, val in rows[index].items():
                residual[col] -= weight*val
    y0 = Q(dict(multipliers["equality"])[0])
    assert y0 == -Q(1,3) and len(residual) == 592 and min(residual) >= 0
    return {"upper_bound":str(-y0), "nonnegative_dual_slacks":len(residual),
            "minimum_slack":str(min(residual)), "equality_rows":len(eq), "upper_rows":len(ub)}


def check_chsh_identity():
    zeros = ((0,0,1),(0,1,1),(0,2,1),(1,0,1),(1,1,1),(1,2,0),(2,0,1),(2,1,3))
    tests = (((0,1),(0,2)), ((0,1),(1,2)), ((0,2),(0,1)), ((1,2),(0,1)))
    # All sides are linear in the 16 unnormalized coordinates.
    for k in range(16):
        v = tuple(Q(int(j == k)) for j in range(16))
        positive = sum(outcomes(v,x,y)[ab] for x,y,ab in zeros) / 3
        slack = sum(2*v[0] - chsh(v,rows,cols,(1,1,1,-1)) for rows,cols in tests) / 12
        assert v[0]/3 - bell(v) == positive + slack


if __name__ == "__main__":
    check_chsh_identity()
    print(json.dumps({**check_witness(), **check_dual(), "independent_chsh_identity":True}, indent=2))
