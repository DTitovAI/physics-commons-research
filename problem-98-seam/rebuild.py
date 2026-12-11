"""Reconstruct and fingerprint all matrices from the archived physical input."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from cells import H, NAMES, prove, sectors
from verify_join import G, LAMBDA, SITE, integer_matrix, weights


def run(archive, output):
    content = archive.read_bytes()
    reference = json.loads(content)
    x = weights(G, LAMBDA, SITE)
    assert reference["g"] == str(G) and reference["h"] == str(H)
    assert reference["gap"] == str(-sum(SITE))
    assert reference["weights"] == dict(zip(NAMES,map(str,x),strict=True))
    counts = {}
    for kind in ("seam","bulk"):
        expected = {(r["mask"],r["parity"]): r for r in reference["blocks"][kind]}
        assert len(expected) == 16
        found = set()
        def check(mask, sign, raw, raw_den, wt, occ, features, exchanges):
            m,d = integer_matrix(raw,raw_den,wt,features,exchanges,x)
            key = (int(mask),sign)
            target = expected[key]
            assert key not in found and m.shape[0] == target["order"] and d == target["denominator"]
            assert prove.block_fingerprint(m,mask,sign,d) == target["sha256"]
            if kind == "bulk":
                assert target["margin"] == target["recorded_row_margin"]-2*m.shape[0] > 0
            else:
                assert int(target["determinant"]) > 0
            found.add(key)
        sectors(kind,check)
        assert found == expected.keys()
        counts[kind] = len(found)
    output.write_text(json.dumps(dict(physical_block_hashes=counts,
        referenced_gram_and_polynomial_record_sha256=sha256(content).hexdigest()),indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.archive,args.output)
