"""Direct physical-spin and all-pattern cross-checks of the two site orderings."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import numpy as np

from operators import CHOSEN, OLD, internal_diagonals, orbit_basis
from cells import COORDS, T, add, dot, face_polys, geometry, norm_word, orbit, total, triangle
from check_orbits import projector
from verify_join import G as OLD_G, SITE as OLD_SITE, ANCHOR, LAMBDA


def physical_quantities():
    spec=json.loads((OLD/"bulk/bulk.json").read_text())
    points=json.loads((OLD/"bulk"/spec["parent"]).read_text())["points"]
    # Recover every centre in matrix order from the two physical spin sites.
    physical=[]
    for pair in spec["groups"][:9]:
        x=min(p[0] for p in pair)
        y=min(p[1] for p in pair)
        assert (x-y)%2==0 and pair[0][2]==pair[1][2]
        physical.append(((x-y)//2,(x+y)//2,pair[0][2]))
    lookup=[points.index(list(c)) for c in physical]
    assert sorted(lookup)==list(range(9))
    return points,physical,lookup


def four_products(points,ids):
    result={():F(1)}
    for i in ids:
        new={}
        for a,x in result.items():
            for b,y in projector(points[i]).items():
                assert set(p[:3] for p in a).isdisjoint(p[:3] for p in b)
                add(new,tuple(sorted(a+b)),x*y)
        result=new
    return result


def audit(file):
    data=json.loads(file.read_text())
    g=F(data["g_numerator"],data["g_denominator"])
    site=[F(n,data["grid"]) for n in data["sites"]]
    coeffs=[F(n,data["grid"]) for n in data["internal"]]
    pairs=orbit_basis()
    pts,physical,lookup=physical_quantities()
    bits=np.array(list(product((0,1),repeat=9)))
    from_matrix=internal_diagonals(bits,pairs)
    for line,row in enumerate(bits):
        triplet={pos for pos,val in zip(physical,row,strict=True) if val}
        for j,(a,b) in enumerate(pairs):
            def occupied(ids):return all(tuple(pts[i]) in triplet for i in ids)
            assert from_matrix[line,j]==int(occupied(a))-int(occupied(b))
    faces,_,_=geometry()
    D={}
    B={}
    for v,z in product(range(2),repeat=2):
        for word,val in projector((0,v,z)).items():add(D,norm_word(word),val)
    for x,y,z in product(range(2),repeat=3):
        for tip in ((x+1,y,z),(x,y+1,z)):
            for word,val in dot(((x,y,z),),(tip,)).items():add(B,norm_word(word),val)
    assert all(orbit(projector(p))==D for p in physical)
    terms=[(v,projector(p)) for v,p in zip(site,physical,strict=True)]
    for face in faces:
        shape=face_polys(face)
        terms.extend(((2*(g-T)/3,shape[0]),((g-T)/3,shape[1])))
    for j,(a,b) in enumerate(pairs):
        terms.extend(((coeffs[j],four_products(pts,a)),(-coeffs[j],four_products(pts,b))))
    local=total(terms)
    assert orbit(local)==total([((g-T),B),(sum(site),D)])
    # Recheck the original stability certificate with the correct matrix-ordered sites.
    a,b,c,d,p,q,va,vb=ANCHOR
    olddelta=OLD_G-T
    old_terms=[(v,projector(pos)) for v,pos in zip(OLD_SITE,physical,strict=True)]
    for face in faces:
        old_terms.extend((-LAMBDA*w/2,projector(pos)) for pos,w in zip(face,(a,b,c,d),strict=True))
        old_terms.extend((w/2,op) for w,op in zip((4*olddelta/3-LAMBDA*p,2*olddelta/3-LAMBDA*q,-LAMBDA*va,-LAMBDA*vb),face_polys(face)))
    A0,B0,A1,B1,A2,B2=COORDS
    small= [(k,projector(pos)) for k,pos in zip((a/2,b/2,c,d,a/2,b/2),COORDS,strict=True)]
    small.extend(((p/2,triangle(A0,B0)),(q,triangle(B1,A1)),(p/2,triangle(A2,B2))))
    for left,right,w in ((A0,A1,va/2),(A1,A2,va/2),(B0,B1,vb/2),(B1,B2,vb/2)):
        small.append((w,dot_physical(left,right)))
    assert total([(F(1),orbit(total(old_terms))),(LAMBDA,orbit(total(small)))])==total([(olddelta,B),(sum(OLD_SITE),D)])
    return dict(physical_to_coordinate_order=lookup,checked_occupation_patterns=len(bits),
                basis_contrasts=len(pairs),physical_bulk_correction_pauli_words=len(local),
                sum_planar_coefficient=str(g-T),sum_triplet_coefficient=str(sum(site)),
                original_0615783_identity_verified=True,old_and_new_single_site_orbits=len(physical))


def dot_physical(left,right):
    # Independent use of the two sites of each dimer for interlayer exchange.
    from cells import endpoints
    return dot(endpoints(left),endpoints(right))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights",type=Path);parser.add_argument("output",type=Path)
    args=parser.parse_args()
    if not __debug__:raise SystemExit("Keep Python assertions enabled.")
    result=audit(args.weights)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(result)

