"""Verify homogeneous stability with physical four-dimer corrections to the bulk."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

import numpy as np
from scipy import sparse

from operators import internal_diagonals, orbit_basis, physical_geometry
from cells import H, T, OLD, groups_at, group, prove, sectors
from certificate import transform
from fine_gram import controls
from verify_join import integer_matrix, positive_integer_block, weights


def physical_orbits(pairs):
    """Directly exhibit an even translation after a lattice symmetry for each pair."""
    points, index = physical_geometry()
    declared = json.loads((OLD/"bulk/bulk.json").read_text())["groups"][:9]
    footprints = [tuple(tuple(tuple(site) for site in declared[index[i]]) for i in piece)
                  for pair in pairs for piece in pair]
    records = []
    for left,right in zip(footprints[::2],footprints[1::2],strict=True):
        goal = frozenset(frozenset(pair) for pair in right)
        match = None
        for symno,sym in enumerate(group()):
            image = [tuple(transform(p,sym) for p in pair) for pair in left]
            for dst in right:
                off = tuple(a-b for a,b in zip(min(dst),min(image[0]),strict=True))
                if any(v%2 for v in off):
                    continue
                moved = frozenset(frozenset(tuple(a+b for a,b in zip(p,off,strict=True)) for p in pair)
                                  for pair in image)
                if moved == goal:
                    match = (symno,off)
                    break
            if match is not None:
                break
        assert match is not None
        records.append(match)
    assert groups_at(points)==tuple(tuple(tuple(p) for p in declared[i]) for i in index)
    return records


def add_internal(mat,den,wt,occ,pairs,coeffs):
    use = lcm(den,*(q.denominator for q in coeffs))
    integers = [int(q*use) for q in coeffs]
    bound = sum(abs(v) for v in integers) * int(wt.max())
    bound += (use//den)*max(abs(int(mat.data.min())),abs(int(mat.data.max())))
    assert bound < 2**62
    diag = wt*(internal_diagonals(occ,pairs) @ np.array(integers,dtype=np.int64))
    result = (mat*(use//den)+sparse.diags(diag,format="csr",dtype=np.int64)).tocsr()
    result.eliminate_zeros()
    result.sort_indices()
    common = gcd(use,int(np.gcd.reduce(result.data)))
    result.data //= common
    return result,use//common


def run(file, scratch, reference=None):
    raw = file.read_bytes()
    data = json.loads(raw)
    g = F(data["g_numerator"],data["g_denominator"])
    y = [F(v,data["grid"]) for v in data["sites"]]
    coeffs = [F(v,data["grid"]) for v in data["internal"]]
    pairs = [tuple(tuple(ids) for ids in pair) for pair in data["pairs"]]
    assert len(y)==9 and sum(y)<0 and pairs==orbit_basis() and len(coeffs)==len(pairs)
    orbits = physical_orbits(pairs)
    onsite = weights(g,F(0),y)
    assert onsite[24:26]==[4*(g-T)/3,2*(g-T)/3]
    from vacuum import test_parent
    spec = json.loads((OLD/"bulk/bulk.json").read_text())
    parent = (OLD/"bulk"/spec["parent"]).read_bytes()
    assert sha256(parent).hexdigest()==spec["parent_sha256"]
    vacuum = test_parent(json.loads(parent),T)
    rows=[]
    reference_rows = {} if reference is None else {(row["mask"],row["parity"]):row for row in reference["blocks"]}
    def check(mask,sign,base,den,wt,occ,features,exchange):
        mat,q = integer_matrix(base,den,wt,features,exchange,onsite)
        mat,q = add_internal(mat,q,wt,occ,pairs,coeffs)
        order = mat.shape[0]
        row = dict(mask=int(mask),parity=sign,order=order,denominator=q,
                   sha256=prove.block_fingerprint(mat,mask,sign,q))
        if reference is None:
            row.update(positive_integer_block(mat,scratch))
            assert row["margin"]>0
        else:
            previous=reference_rows[(int(mask),sign)]
            assert all(previous[k]==v for k,v in row.items())
            assert previous["recorded_row_margin"]-2*order==previous["margin"]>0
        rows.append(row)
        print(mask,sign,order,row.get("margin","matched"),flush=True)
    sectors("bulk",check)
    assert len(rows)==16 and sum(row["order"] for row in rows)==184754
    result=dict(g=str(g),h=str(H),uniform_gap=str(-sum(y)),weights_sha256=sha256(raw).hexdigest(),
                group_sha256=sha256((OLD/"bulk/bulk.json").read_bytes()).hexdigest(),
                parent_sha256=spec["parent_sha256"],physical_site_permutation=physical_geometry()[1],
                physical_orbits=orbits,vacuum_words=vacuum,controls=controls(),blocks=rows)
    if reference is not None:
        for k in result:
            if k!="blocks":assert json.dumps(result[k])==json.dumps(reference[k]),k
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--scratch",type=Path)
    parser.add_argument("--reconstruct",type=Path)
    args=parser.parse_args()
    if not __debug__:raise SystemExit("Keep Python assertions enabled.")
    reference=json.loads(args.reconstruct.read_bytes()) if args.reconstruct else None
    result=run(args.weights,args.scratch,reference)
    if reference:
        result={"matched_blocks":len(result["blocks"]),"weights_sha256":result["weights_sha256"],
                "certificate_sha256":sha256(args.reconstruct.read_bytes()).hexdigest()}
    args.output.write_text(json.dumps(result,indent=2)+"\n")

