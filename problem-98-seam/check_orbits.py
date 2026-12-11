"""Direct Pauli expansion of the final correction, independent of sector assembly."""

from fractions import Fraction as F
import argparse
import json
from itertools import product
from pathlib import Path

from cells import COORDS, OLD, T, add, dot, endpoints, face_polys, geometry, groups_at, norm_word, orbit, total, triangle
from verify_join import ANCHOR, G, LAMBDA, SITE


def projector(coord):
    i, j = endpoints(coord)
    return total([(F(3,4), {(): F(1)}), (F(1), dot((i,), (j,)))])


def vertical(i, j):
    return dot(tuple(endpoints(i)), tuple(endpoints(j)))


def run(output):
    faces, bottom, top = geometry()
    spec = json.loads((OLD / "bulk/bulk.json").read_text())
    points = json.loads((OLD / "bulk" / spec["parent"]).read_text())["points"]
    cell_d = {}
    for x, z in product(range(2), repeat=2):
        for word, value in projector((0,x,z)).items():
            add(cell_d, norm_word(word), value)
    cell_b = {}
    for x, y, z in product(range(2), repeat=3):
        for tip in ((x+1,y,z),(x,y+1,z)):
            for word, value in dot(((x,y,z),), (tip,)).items():
                add(cell_b, norm_word(word), value)
    assert all(orbit(projector(p)) == cell_d for p in points)
    delta = G-T
    a, b, c, d, p, q, va, vb = ANCHOR
    def fcell(face):
        poly = face_polys(face)
        terms = [(-LAMBDA*w, projector(i)) for i,w in zip(face, (a,b,c,d))]
        for w, op in zip((4*delta/3-LAMBDA*p, 2*delta/3-LAMBDA*q,
                          -LAMBDA*va, -LAMBDA*vb), poly):
            terms.append((w,op))
        return total(terms)
    physical_pairs = groups_at(points)
    declared = [tuple(tuple(p) for p in pair) for pair in spec["groups"] if len(pair) == 2]
    ordered = [points[physical_pairs.index(pair)] for pair in declared]
    charge = [(y,projector(i)) for i,y in zip(ordered,SITE,strict=True)]
    extra = total(charge + [(F(1,2),fcell(face)) for face in faces])
    A0,B0,A1,B1,A2,B2 = COORDS
    small = total(list(zip((a/2,b/2,c,d,a/2,b/2), map(projector,COORDS), strict=True)) + [
        (p/2,triangle(A0,B0)), (q,triangle(B1,A1)), (p/2,triangle(A2,B2)),
        (va/2,vertical(A0,A1)), (va/2,vertical(A1,A2)),
        (vb/2,vertical(B0,B1)), (vb/2,vertical(B1,B2))])
    displayed_small = total([(2*delta/3,triangle(A0,B0)), (2*delta/3,triangle(B1,A1)),
                             (2*delta/3,triangle(A2,B2)),
                             (F(-1,2),fcell(bottom)),(F(-1,2),fcell(top))])
    assert displayed_small == total([(LAMBDA, small)])
    left = total([(F(1),orbit(extra)), (LAMBDA,orbit(small))])
    right = total([(delta,cell_b), (sum(SITE),cell_d)])
    assert left == right
    output.write_text(json.dumps(dict(single_dimer_orbits=len(points), face_orbits=4,
        bulk_correction_words=len(extra), small_fragment_words=len(small),
        final_period_cell_words=len(right), planar_coefficient=str(delta),
        triplet_coefficient=str(sum(SITE))), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.output)
