"""Certify the smaller uniform triplet charge on the archived bulk fragment."""

import argparse
from fractions import Fraction as F
import json
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy import sparse

from cells import OLD, T, H, ov, prove, explicit_physical
from fine_gram import certify

PENALTY=F(81,2000000)


def run(scratch,output):
    from exact import folder
    from hashlib import sha256
    from vacuum import test_parent
    raw=(folder/"bulk.json").read_bytes()
    assert sha256(raw).hexdigest()=="0ee23f7f96ebd30081a67b45abccbc433960aa9049877c679bcb8a5319973825"
    spec=json.loads(raw)
    parent=(folder/spec["parent"]).read_bytes()
    assert sha256(parent).hexdigest()==spec["parent_sha256"]
    rec=json.loads(parent)
    assert F(spec["coupling"])==T and F(spec["interlayer"])==H
    assert F(spec["constant_lift"])==F(spec["per_square_penalty"])==0
    spec["per_dimer_lift"]=str(PENALTY/9)
    prove.enable()
    vacuum_words=test_parent(rec,T)
    blocks=[]
    def observe(mask,st,matrix,den):
        for parity,block in zip((1,-1),prove.spin_flip_blocks(matrix,st,rec),strict=True):
            if not block.shape[0]:
                continue
            for shift in (25,27,24,28,23):
                try:
                    with TemporaryDirectory(dir=scratch) as tmp:
                        proof=certify(block,tmp,shift,tile=512)
                except np.linalg.LinAlgError:
                    print("new shift",mask,parity,shift,flush=True)
                    continue
                if proof["margin"]>0:
                    break
            else:
                raise ArithmeticError((mask,parity,"unverified"))
            blocks.append(dict(mask=int(mask),parity=parity,denominator=den,
                               sha256=prove.block_fingerprint(block,mask,parity,den),**proof))
            print("certified charge",mask,parity,block.shape[0],proof["margin"],flush=True)
    prior=ov.make
    try:
        ov.make=lambda r,g:explicit_physical(r,g,H)
        record=ov.verify(spec,rec,False,sector_observer=observe)
    finally:
        ov.make=prior
    assert len(blocks)==16 and sum(b["order"] for b in blocks)==record["total_dimension"]==184754
    data=dict(source_sha256=sha256(raw).hexdigest(),parent_sha256=spec["parent_sha256"],
              vacuum_words=vacuum_words,charge=str(PENALTY),g=str(T),h=str(H),
              direct_entries_checked=record["direct_entries_checked"],periods=record["periodic_support"],
              blocks=blocks)
    output.write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path)
    ap.add_argument("--scratch",type=Path)
    args=ap.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.scratch,args.output)
