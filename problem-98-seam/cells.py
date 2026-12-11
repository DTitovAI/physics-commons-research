"""Exact physical matrices for the twenty-spin fragment and the three-layer seam."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import lcm
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = next(p for p in (HERE.parent / "problem-98-refinement",
                       ROOT / "research-2026-12-06/problem-98-refinement")
           if (p / "bulk/bulk.json").is_file())
sys.path.insert(0, str(OLD))
from exact import ov, prove, explicit_physical
from certificate import dot, add, group, norm_word, translated
from mixed_cells import endpoints, apices

T = F(153951,250000)
H = F(9,100)
FACE = ("tri0","tri1","vA","vB","h0","h1","diagA","diagB")
NAMES = [f"site{i}" for i in range(9)] + [f"pattern{i}" for i in range(1,16)] + list(FACE) + ["delta"]
COORDS = [(u,0,z) for z in range(3) for u in range(2)]
# A source or opposite-layer spectator commutes with the exchange if it
# acts on a dimer outside the two exchange endpoints.
PROBES = (("tri0_QA1", 0, (2,)), ("tri1_QB0", 1, (1,)),
          ("vA_QB0", 2, (1,)), ("vB_QA0", 3, (0,)))
ENDS = ((0,1), (3,2), (0,2), (1,3), (0,1), (2,3), (0,3), (1,2))


def all_spectators():
    result = []
    for j, endpoints_ in enumerate(ENDS):
        u, v = sorted(set(range(4)) - set(endpoints_))
        for selected in ((u,), (v,), (u, v)):
            name = FACE[j] + "_Q" + "".join(str(i) for i in selected)
            result.append((name, j, selected))
    return result


def groups_at(coords):
    return tuple(tuple(sorted(endpoints(p))) for p in coords)


def triangle(c1, c2):
    """The entire source dimer and the unique physical tip on the destination."""
    hit = set(apices(c1)) & set(endpoints(c2))
    assert len(hit) == 1
    return dot(tuple(endpoints(c1)), (hit.pop(),))


def face_polys(coords):
    a,b,c,d = coords
    def tt(i,j):
        return dot(tuple(endpoints(i)),tuple(endpoints(j)))
    return [triangle(a,b), triangle(d,c), tt(a,c), tt(b,d), tt(a,b), tt(c,d), tt(a,d), tt(b,c)]


def total(terms):
    poly = {}
    for weight, source in terms:
        for word, coef in source.items():
            add(poly,word,weight*coef)
    return poly


def orbit(poly):
    result = {}
    for sym in group():
        for word, c in translated(poly,sym):
            add(result,norm_word(word),F(4,len(group()))*c)
    return result


def geometry():
    """Check the exchange-orbit identities and the field counts on physical tori."""
    faces = [[(0,0,0),(1,0,0),(0,0,1),(1,0,1)],
             [(0,-1,0),(0,0,0),(0,-1,1),(0,0,1)]]
    bottom = COORDS[:4]
    top = COORDS[4:] + COORDS[2:4]
    all_faces = [*faces, bottom, top]
    refs = list(map(orbit, face_polys(bottom)))
    def periodic_anchors(box):
        return [(x,y,z) for x,y,z in product(*(range(L) for L in box)) if (x-y)%2 == 0]
    for face in all_faces:
        assert list(map(orbit,face_polys(face))) == refs
    assert refs[0]==refs[1]
    expected = {}
    for x,y,z in product(range(2),repeat=3):
        for dest in ((x+1,y,z),(x,y+1,z)):
            for w,v in dot(((x,y,z),),(dest,)).items():
                add(expected,norm_word(w),v)
    assert total([(F(2),refs[0])]) == expected
    # For arbitrary diagonal face projectors, a single physical symmetry followed
    # by one even translation must carry all FOUR marked dimers in their order.
    from certificate import transform
    def equivalent(face):
        reference = groups_at(bottom)
        want = groups_at(face)
        for sym in group():
            image = [tuple(sorted(transform(p,sym) for p in pair)) for pair in reference]
            off = tuple(a-b for a,b in zip(want[0][0],image[0][0]))
            if any(x%2 for x in off):
                continue
            moved = tuple(tuple(tuple(a+b for a,b in zip(p,off)) for p in pair) for pair in image)
            if moved == want:
                return True
        return False
    assert all(equivalent(f) for f in all_faces)
    footprint = tuple(p for pair in groups_at(COORDS) for p in pair)
    for sym in group():
        image = [transform(p, sym) for p in footprint]
        assert all(max(axis) - min(axis) <= 2 for axis in zip(*image))
    for box in ((4,4,4),(4,6,8),(6,8,4)):
        assert len({tuple(a%l for a,l in zip(p,box)) for p in footprint}) == 12
        assert len(periodic_anchors(box))*2 == int(np.prod(box))
    return faces, bottom,top


def face_bits(occ, face):
    return sum(occ[:,site].astype(np.int32) << k for k,site in enumerate(face))


def content(small, group_list, faces, bottom, top):
    coords = [bottom,top] if small else faces
    lookup = {pair:k for k,pair in enumerate(group_list)}
    ix = [[lookup[pair] for pair in groups_at(face)] for face in coords]
    polys = [face_polys(face) for face in coords]
    sign = -1 if small else 1
    exch = {name:total([(F(sign,2),p[j]) for p in polys]) for j,name in enumerate(FACE)}
    if small:
        # One normalized translation orbit of a directed triangle is B/2.
        exch["delta"] = total([(F(2,3),polys[0][0]),(F(2,3),polys[0][1]),(F(2,3),polys[1][0])])
    return ix,exch


def diagonals(small,occ,faces):
    """Twice each diagonal transfer, before the nonorthonormal basis norm."""
    features=np.zeros((len(occ),len(NAMES)),dtype=np.int16)
    if not small:
        features[:,:9] = 2*occ
    sign = -1 if small else 1
    for face in faces:
        pat=face_bits(occ,face)
        for j in range(1,16):
            features[:,8+j] += sign*(pat==j)
    return features


def sectors(kind, observer, face_probes=False):
    """Supply each spin-flip block, its denominator, occupations and exchange matrices."""
    prove.enable()
    faces,bottom,top=geometry()
    small=kind=="seam"
    assert small or kind=="bulk"
    if small:
        gs=groups_at(COORDS)
        rec={"points":COORDS,"extra":[]}
        parent_pencil=ov.LocalPencil(total([(F(1),triangle(COORDS[0],COORDS[1])),
                                           (F(1),triangle(COORDS[3],COORDS[2])),
                                           (F(1),triangle(COORDS[4],COORDS[5]))]),{},declared_groups=gs)
    else:
        source=OLD / "bulk"
        raw=(source/"bulk.json").read_bytes()
        assert sha256(raw).hexdigest()=="0ee23f7f96ebd30081a67b45abccbc433960aa9049877c679bcb8a5319973825"
        spec=json.loads(raw)
        pr=(source/spec["parent"]).read_bytes()
        assert sha256(pr).hexdigest()==spec["parent_sha256"]
        rec=json.loads(pr)
        gs=tuple(tuple(tuple(p) for p in g) for g in spec["groups"])
        spec["per_dimer_lift"]="0"
        assert spec["constant_lift"]=="0" and F(spec["coupling"])==T and F(spec["interlayer"])==H
        parent_pencil=ov.local_base(rec,gs)
    face_indices,polys=content(small,gs,faces,bottom,top)
    probe_defs = PROBES if face_probes is True else (face_probes or ())
    if probe_defs:
        for f, coords in enumerate((bottom, top) if small else faces):
            p = face_polys(coords)
            for j in sorted({j for _, j, _ in probe_defs}):
                polys[(f, j)] = total([(F(-1 if small else 1, 2), p[j])])
    ops={key:ov.LocalPencil(p,{},declared_groups=gs) for key,p in polys.items()}
    for op in ops.values():
        assert set(op.active)<=set(parent_pencil.active)
        op.active,op.passive=parent_pencil.active,parent_pencil.passive
    def measure(mask,states,bare,den):
        k=len(rec["points"])
        seq,z=parent_pencil.states(mask)
        assert np.array_equal(seq,states)
        norm=1+z.astype(np.int64)%2
        occ=np.column_stack([((states>>(2*j))&3)!=0 for j in range(k)])
        # Flip exchanges t+ and t- while preserving Q. The first representative
        # of each flip orbit has the same occupancy as its signed partner.
        codes=sum(occ[:,i].astype(np.int64)<<i for i in range(k))
        def flip(matrix): return prove.spin_flip_blocks(matrix,states,rec)
        norms=flip(sparse.diags(norm,format="csr",dtype=np.int64))
        patterns=flip(sparse.diags(norm*(codes+1),format="csr",dtype=np.int64))
        bare_pair=flip(bare) if bare is not None else [None,None]
        mats=[{},{}]
        for key,op in ops.items():
            ids,(m,_)=op.matrices(mask)
            assert np.array_equal(states,ids)
            if m.nnz:
                pair=flip(m)
                for i,M in enumerate(pair):
                    mats[i][key]=(M,op.den[0])
        for i in (0,1):
            wt=norms[i].diagonal()
            if not len(wt):
                continue
            vals=patterns[i].diagonal()
            assert np.all(vals%wt==0)
            bits=vals//wt - 1
            local_occ=np.column_stack([(bits>>j)&1 for j in range(k)])
            if probe_defs:
                individual = {key: mats[i].pop(key) for key in list(mats[i]) if isinstance(key, tuple)}
                for key, j, spectators in probe_defs:
                    pieces = []
                    for f, face in enumerate(face_indices):
                        if (f, j) not in individual:
                            continue
                        m, denom = individual[(f, j)]
                        val = local_occ[:, [face[k] for k in spectators]].prod(axis=1)
                        gated = m.multiply(val[:, None]).tocsr()
                        gated.eliminate_zeros()
                        assert (gated-gated.T).nnz == 0
                        pieces.append((gated, denom))
                    if pieces:
                        denom = lcm(*(q for _, q in pieces))
                        m = sum((a * (denom//q) for a, q in pieces),
                                sparse.csr_matrix((len(wt), len(wt)), dtype=np.int64))
                        mats[i][key] = m, denom
            observer(mask,1-2*i,bare_pair[i],den,wt,local_occ,
                     diagonals(small,local_occ,face_indices),mats[i])
    if small:
        count=0
        for mask in range(1<<len(parent_pencil.passive)):
            states,_=parent_pencil.states(mask)
            if len(states):
                count+=len(states)
                measure(mask,states,None,1)
        assert count==923 and len(parent_pencil.passive)==3
    else:
        old=ov.make
        try:
            ov.make=lambda r,g:explicit_physical(r,g,H)
            summary=ov.verify(spec,rec,False,sector_observer=measure)
        finally:
            ov.make=old
        assert summary["total_dimension"]==184754 and parent_pencil.passive==[1,4,7]
