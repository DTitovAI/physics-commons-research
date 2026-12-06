"""Reconstruct and compare exact matrices only. The full positivity replay is replay.py."""

import argparse
from fractions import Fraction as F
from results import HERE, CASES, read, audit
from verify import (
    overlap_verify,
    identities,
    prove,
    explicit_physical,
    extended_identity,
)
from replay import identities as labels
from vacuum import check as check_vacuum


def match(name):
    root = HERE / name
    archived = read(root / "proof.json")
    audit(name, root, archived)
    spec = read(root / "bulk.json")
    parent = read(root / spec["parent"])
    check_vacuum(name)
    found = []

    def observe(mask, states, matrix, den):
        digest = prove.fingerprint(mask, states, matrix, den)
        pair = prove.spin_flip_blocks(matrix, states, parent)
        for parity, block in zip((1, -1), pair, strict=True):
            n = block.shape[0]
            if n:
                found.append(
                    (
                        int(mask),
                        parity,
                        n,
                        digest,
                        prove.block_fingerprint(block, mask, parity, den),
                        den,
                    )
                )

    h = F(spec["interlayer"])
    rho = F(spec.get("damping", "1"))
    overlap_verify.enable()
    old = overlap_verify.make
    simple = identities.verify_simple_parent
    try:
        identities.verify_simple_parent = extended_identity
        overlap_verify.make = lambda rec, g: explicit_physical(rec, g, h, rho)
        result = overlap_verify.verify(spec, parent, False, sector_observer=observe)
    finally:
        overlap_verify.make = old
        identities.verify_simple_parent = simple
    assert sorted(found) == labels(archived)
    assert result["total_dimension"] == archived["total_dimension"]
    assert result["periodic_support"]["minimum_even_sides"] == [4, 4, 4]
    assert not result["full_positivity"]
    print(
        name,
        "matched",
        len(found),
        "signed matrices, total order",
        result["total_dimension"],
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=sorted(CASES), nargs="+")
    args = ap.parse_args()
    print(
        "Matrix hashes and physical identities only. Positivity is not recomputed.",
        flush=True,
    )
    for name in args.only or list(CASES):
        match(name)
