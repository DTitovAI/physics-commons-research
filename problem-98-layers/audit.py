"""Independent checks of the lattice tilings, interpolation and negative controls."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from verify_ribbons import G, H, HERE, read_weights
from verify_spins import window
from verify_square import square


def square_geometry(lx, ly, z, offsets):
    # Work in physical spin coordinates. Recover the neighbouring target from
    # each actual triangle tip, then check the independent dimer-centre tiling.
    assert lx % 6 == ly % 6 == 0 and min(lx, ly) >= 6
    anchors = [(x, y) for x in range(lx) for y in range(ly) if (x-y) % 2 == 0]
    owner, tips = {}, {}
    for x,y in anchors:
        p = [((x+i) % lx, (y+j) % ly) for i,j in product(range(2), repeat=2)]
        d = (0,3) if (x+z) % 2 == 0 else (1,2)
        for j in d:
            assert p[j] not in owner
            owner[p[j]] = (x,y)
        tips[(x,y)] = [p[j] for j in range(4) if j not in d]
    assert len(owner) == lx*ly
    actual = {(s,owner[t]) for s in anchors for t in tips[s]}
    incoming = {}
    for x,y in anchors:
        for sign in (-1,1):
            du,dv = (sign,0) if (x+z)%2 == 0 else (0,sign)
            dest = ((x+du+dv)%lx, (y-du+dv)%ly)
            matched = [t for t in tips[x,y] if owner[t] == dest]
            key = (dest, int(sign > 0))
            assert len(matched) == 1 and key not in incoming
            incoming[key] = matched[0]
    assert len(set(incoming.values())) == lx*ly
    sites, template = square()
    internal = set()
    count = 0
    for x,y in anchors:
        u,v = (x-y)//2, (x+y)//2
        r,s = (u-offsets[0]) % 3, (v-offsets[1]) % 3
        if r or s:
            continue
        tile = {((x+i+j) % lx, (y-i+j) % ly) for i,j in product(range(3),repeat=2)}
        assert len(tile) == 9
        edges = {e for e in actual if e[0] in tile and e[1] in tile}
        assert len(edges) == 12 and edges.isdisjoint(internal)
        # Transposing both axes turns the template into the opposite phase.
        order = [(j,i) if (x+z)%2 else (i,j) for i,j in sites]
        ids = [((x+i+j)%lx, (y-i+j)%ly) for i,j in order]
        predicted = set()
        for _, args in template:
            if len(args) == 3:
                source, target, tip = args
                predicted.add((ids[source], incoming[ids[target], tip]))
        physical = {(i,t) for i in tile for t in tips[i] if owner[t] in tile}
        assert predicted == physical
        internal.update(edges)
        count += 1
    assert 9*count == len(anchors) and 3*len(internal) == 2*len(actual)
    # A square block changes colour across each remaining seam on the torus.
    def colour(site):
        x, y = site
        u, v = (x-y)//2, (x+y)//2
        return ((u-offsets[0])//3 + (v-offsets[1])//3) % 2
    assert all((colour(i) == colour(j)) == ((i,j) in internal) for i,j in actual)
    return count


def mixing():
    base_g = F(307879, 500000)
    base_gap = F(8954533,14270100000000)
    cases = {}
    for name, a in (("ribbon",F(851,1000)), ("square",F(81,100))):
        cases[name] = {}
        for height, v in ((4,F(3,2)),(8,F(71,50)),(10,F(1411,1000))):
            gap = 1-a-H*v
            isolated = G*(1-H*v)/a
            wt = (isolated-G)/(isolated-base_g)
            s = wt*base_g
            assert gap > 0 and 0 < wt < 1 and wt*base_g+(1-wt)*isolated == G
            assert 1 - isolated*a/G - H*v == 0
            cases[name][height] = dict(gap_at_zero_seam=str(gap), cut_endpoint=str(isolated),
                                      seam_endpoint=str(s), gap_at_endpoint=str(wt*base_gap))
    assert F(cases["square"][10]["seam_endpoint"]) > F(4771,10000)
    assert F(cases["ribbon"][10]["seam_endpoint"]) > F(3285,10000)
    return cases


def rejected(call):
    try:
        call()
    except AssertionError:
        return True
    raise AssertionError("The deliberately invalid change was accepted")


def checks():
    with TemporaryDirectory() as temp:
        doc = json.loads((HERE / "ribbon_weights.json").read_text())
        doc["numerators"][0][0] += 1
        f = Path(temp) / "altered.json"
        f.write_text(json.dumps(doc))
        rejected(lambda: read_weights(f))
    charge = [F(3,500),F(6,125),F(3,500)]
    rejected(lambda: window((1,1,1), F(1,2), charge, [F(0)]*3))
    # Exact expectations of the dimer-centre checkerboard product. At each
    # dimer both spins point the same way. All adjacent dimers are antiparallel.
    assert 1-G-H == F(7,25)
    assert -F(1,4) < -F(7,500)/G and -F(1,3) < -F(11,200)/G
    boxes = [square_geometry(x,y,z,off) for x,y in ((6,6),(12,12),(12,18))
             for z in range(2) for off in product(range(3),repeat=2)]
    pi_rotations = ((1,-1,-1),(-1,1,-1),(-1,-1,1))
    assert all(F(sum(values),3) == -F(1,3) for values in zip(*pi_rotations))
    ranges = mixing()
    mx = F(ranges["square"][10]["seam_endpoint"])
    assert -mx/3 < -F(159,1000)
    return dict(mixing=ranges, aligned_square_negative_endpoint_at_height_ten=str(-mx/3),
                square_physical_geometry_checks=len(boxes),
                distinct_square_counts=sorted(set(boxes)), negative_controls_rejected=2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(checks(), indent=2))
