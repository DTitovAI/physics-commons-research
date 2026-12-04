"""Verify the rational data in the periodic local-optimality proof, with Python 3.9+."""
import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

from contacts import contacts, cross, dot, sub
from packing import add, certificate
from rigidity import det, N1, N2, N3, N4, N5, N6


def halfspaces(tetra):
    inequalities = []
    for index,opposite in enumerate(tetra):
        a,b,c = [p for j,p in enumerate(tetra) if j!=index]
        normal = cross(sub(b,a),sub(c,a))
        bound = dot(normal,a)
        if dot(normal,opposite)>bound:
            normal,bound = tuple(-v for v in normal),-bound
        inequalities.append((normal,bound))
    return inequalities


def intersection(tetra,neighbor):
    faces = halfspaces(tetra)+halfspaces(neighbor)
    points = set()
    for (a,h),(b,k),(c,l) in combinations(faces,3):
        bc,ca,ab = cross(b,c),cross(c,a),cross(a,b)
        determinant = dot(a,bc)
        if determinant:
            p = tuple(F(h*x+k*y+l*z,determinant) for x,y,z in zip(bc,ca,ab))
            if all(dot(n,p)<=s for n,s in faces):
                points.add(p)
    return sorted(points)


def matrix(cell,tetra):
    centers = [tuple(F(sum(v),4) for v in zip(*t)) for t in tetra]
    rows, planar, counts = [], set(), []
    for i,j,m,n in contacts():
        shift = tuple(sum(x*b[k] for x,b in zip(m,cell)) for k in range(3))
        points = intersection(tetra[i],[add(q,shift) for q in tetra[j]])
        assert points
        counts.append(len(points))
        if any(any(cross(sub(b,a),sub(c,a))) for a,b,c in combinations(points,3)):
            planar.add((i,j,m,n))
        for p in points:
            a = n+cross(sub(p,centers[i]),n)
            b = n+cross(sub(p,add(centers[j],shift)),n)
            w = [F(0)]*33
            for k in range(6):
                w[6*i+k] -= a[k]
                w[6*j+k] += b[k]
            for r in range(3):
                for c in range(3):
                    w[24+3*r+c] = m[r]*n[c]
            rows.append(w)
    return rows,planar,counts


def rank_mod(rows,prime=101):
    pivots = {}
    for row in rows:
        w = [F(x).numerator*pow(F(x).denominator,-1,prime)%prime for x in row]
        for i in range(len(w)):
            value = w[i]%prime
            if not value:
                continue
            if i not in pivots:
                inv=pow(value,-1,prime)
                pivots[i]=[x*inv%prime for x in w[i:]]
                break
            for j,c in enumerate(pivots[i],i):
                w[j]=(w[j]-value*c)%prime
    return len(pivots)



def supercell_test(cell,tetra,rows,sizes,images):
    """Build an independent multi-cell matrix, including oblique periods."""
    cells=list(product(*(range(h) for h in sizes)))
    index={r:k for k,r in enumerate(cells)}
    assert len(cells)==len({tuple(sum(r[k]*images[k][l] for k in range(3))%v
                                      for l,v in enumerate(sizes)) for r in product(range(max(sizes)),repeat=3)})
    centers=[tuple(F(sum(v),4) for v in zip(*t)) for t in tetra]
    records=[]
    for i,j,m,n in contacts():
        v=tuple(sum(x*b[k] for x,b in zip(m,cell)) for k in range(3))
        for p in intersection(tetra[i],[add(q,v) for q in tetra[j]]):
            records.append((i,j,m,n+cross(sub(p,centers[i]),n),n+cross(sub(p,add(centers[j],v)),n)))
    assert len(records)==len(rows)
    N=24*len(cells);mat=[]
    for r in cells:
        for (i,j,m,a,b),prototype in zip(records,rows):
            neighbor=tuple((r[l]+sum(m[k]*images[k][l] for k in range(3)))%v for l,v in enumerate(sizes))
            w=[0]*N+prototype[-9:]
            for k in range(6):
                w[24*index[r]+6*i+k]-=a[k]
                w[24*index[neighbor]+6*j+k]+=b[k]
            mat.append(w)
    fixed=rank_mod([w[:N] for w in mat]); variable=rank_mod([w[6:] for w in mat]);
    assert fixed==N-3 and variable==N+2
    return dict(quotient=sizes,generator_images=images,number_of_cells=len(cells),
                fixed_cell_rank=fixed,gauge_fixed_variable_cell_rank=variable)

def verify():
    pack=certificate()
    cell=pack['lattice']
    rows,planar,counts=matrix(cell,pack['tetrahedra'])
    diagonal=(1,1,1)
    planar_needed={(0,1,(0,0,0),(-1,-1,-1)),(2,3,(0,0,0),diagonal),
                   (0,2,(-1,1,0),N1),(0,2,(0,1,0),N1),(0,2,(0,0,0),N2),
                   (0,2,(0,1,-1),N4),(1,3,(-1,0,-1),N3),(1,3,(0,0,-1),N3),
                   (1,3,(-1,0,0),N5),(1,3,(-1,1,-1),N6)}
    assert planar_needed==planar
    assert det(N1,N3,diagonal) and det(N2,N5,diagonal)
    assert any(cross(N1,N4)) and any(cross(N3,N6))
    assert any(cross(diagonal,N4)) and any(cross(diagonal,N6))
    # Rows of cofactors divided by det(L) give d(log det L)/dL_rc.
    volume=det(*cell)
    gradient = [F(x,volume) for i in range(3) for x in cross(cell[(i+1)%3],cell[(i+2)%3])]
    stress=[F(s) for s in Path(__file__).with_name('stress.txt').read_text().splitlines()]
    weights,pressure=stress[:-1],stress[-1]
    assert len(weights)==len(rows) and min(stress)>0
    actual=[sum(w*c for w,c in zip(weights,column)) for column in zip(*rows)]
    assert actual==[0]*24+[pressure*x for x in gradient]
    # Fix particle zero's translation and rotation. A modular minor gives a
    # rank lower bound over Q; the explicit nonzero vector gives the upper bound.
    rank=rank_mod([row[6:] for row in rows]); assert rank==26
    z=(0,0,0);shift=(1,F(1,2),F(3,2)); B=(z,(-1,F(1,2),-F(1,2)),(0,F(2,3),F(4,3)))
    mode=z+z+z+z+shift+z+shift+z+sum(B,())
    assert all(dot(row,mode)==0 for row in rows)
    # Extract all coefficients of det(L+tB)/det(L) by multilinearity in rows.
    coefficients=[]
    for k in range(4):
        total=sum(det(*(B[i] if i in subset else cell[i] for i in range(3))) for subset in combinations(range(3),k))
        coefficients.append(F(total,volume))
    assert coefficients==[1,0,F(1,168156),0]
    tested=[supercell_test(cell,pack['tetrahedra'],rows,size,images) for size,images in [
        ((3,),((1,),(1,),(2,))),((5,),((1,),(2,),(3,))),((2,3),((1,1),(1,0),(0,2)))]]
    return dict(supercell_tests_mod_101=tested,contact_pairs=len(counts),points_per_pair=counts,wrench_rows=len(rows),
                positive_weights=len(weights),minimum_weight=str(min(weights)),hydrostatic_factor=str(pressure),
                planar_contacts=len(planar),fixed_body_gauge_columns=27,rank_mod_101=rank,
                center_mode=[[str(x) for x in t] for t in [z,z,shift,shift]],
                angular_mode=[z]*4,period_change=[[str(v) for v in b] for b in B],
                normalized_volume_polynomial=[str(v) for v in coefficients])


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
