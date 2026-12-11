"""Replay the twenty-spin fragment and certify its smaller bulk energy offset."""

import argparse
from fractions import Fraction as F
import hashlib
import inspect
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
PROPOSAL = F(933, 62500)
PENALTY = F(299, 20000)
SOURCE_HASH = "cb0eacc98c72a4ed69d3936daa56b72e698938edcbe3740a172d2e9fdb1b93a2"
GRAM_HASH = "b4b132e82540db9581e9ee4285ee1c06be95c6a515e3bb0c227fa7e7b72b2272"


def corrected_block(matrix, weights, units, denominator, gram, scratch):
    """An integer Gram residual for the proposal also bounds the target."""
    bits = 31
    largest = max(abs(int(matrix.data.min())), abs(int(matrix.data.max())))
    grid = 2 * bits - (largest.bit_length() + 2)
    correction = (1 << grid) * units * int(weights.min())
    for shift in (19, 20, 18, 21):
        with TemporaryDirectory(dir=scratch) as tmp:
            try:
                trial = gram(matrix, tmp, bits=bits, shift_bits=shift, tile=512)
                assert trial["grid"] == grid
                signed = trial["min_integer_margin"]
            except np.linalg.LinAlgError:
                continue
            except ArithmeticError as exc:
                # In this pinned verifier only its final, post-Gram row-sum test
                # emits this message. All coefficient and overflow checks precede it.
                match = re.fullmatch(r"exact residual is not strictly diagonally dominant: (-?[0-9]+)", str(exc))
                if not match:
                    raise
                signed = int(match.group(1))
        if signed + correction > 0:
            return dict(order=matrix.shape[0], denominator=denominator,
                        proposal_grid=grid, bits=bits, shift=shift, minimum_norm=int(weights.min()),
                        proposal_residual=signed, minimum_added_diagonal=correction,
                        target_minimum_margin_lower_bound=signed+correction)
    raise ArithmeticError("No positive residual for the target block")


def replay(scratch, existing=None):
    paths = (HERE.parent / "problem-98-correlations",
             HERE.parents[1] / "research-2026-12-06" / "problem-98-correlations")
    work = next(p for p in paths if (p / "energy" / "bulk.json").is_file())
    sys.path.insert(0, str(work))
    from verify import prove, overlap_verify as ov, explicit_physical
    from vacuum import check as check_vacuum
    source = work / "energy"
    initial = (source / "bulk.json").read_bytes()
    assert hashlib.sha256(initial).hexdigest() == SOURCE_HASH
    spec = json.loads(initial)
    parent = (source / spec["parent"]).read_bytes()
    assert hashlib.sha256(parent).hexdigest() == spec["parent_sha256"]
    assert hashlib.sha256(Path(inspect.getfile(prove.verify_disk_gram)).read_bytes()).hexdigest() == GRAM_HASH
    assert F(spec["constant_lift"]) == F(3,200)
    assert F(spec["per_dimer_lift"]) == F(spec["per_square_penalty"]) == 0
    assert F(spec["coupling"]) == F(63,100) and F(spec["interlayer"]) == F(9,100)
    check_vacuum("energy")
    prove.enable()
    spec["constant_lift"] = str(PROPOSAL)
    parent = json.loads(parent)
    rec = ov.physical_record(parent, F(63,100))
    groups = tuple(tuple(tuple(point) for point in group) for group in spec["groups"])
    base = ov.local_base(rec, groups)
    ov.make = lambda rec, g: explicit_physical(rec, g, F(9,100))
    blocks = []

    if existing is not None:
        # Independently reassemble the physical fragment at its final offset.
        # This run never uses the proposal or its diagonal change of coordinates.
        spec["constant_lift"] = str(PENALTY)
        identities = {}
        def compare(mask, states, raw, den):
            for sign, mat in zip((1,-1), prove.spin_flip_blocks(raw, states, rec), strict=True):
                if mat.shape[0]:
                    identities[mask, sign] = (mat.shape[0], den, prove.block_fingerprint(mat, mask, sign, den))
        direct = ov.verify(spec, parent, False, sector_observer=compare)
        saved = {(b["mask"], b["parity"]): (b["dimension"], b["denominator"], b["target_sha256"])
                 for b in existing["blocks"]}
        assert direct["total_dimension"] == 184754 and len(identities) == 16 and identities == saved
        assert existing["target_offset"] == str(PENALTY) and existing["source_sha256"] == SOURCE_HASH
        return dict(independent_target_block_hashes=len(identities), target_offset=str(PENALTY),
                    direct_entries_checked=direct["direct_entries_checked"], total_dimension=direct["total_dimension"])

    def observe(mask, states, raw, den):
        regenerated, zeros = base.states(mask)
        assert np.array_equal(regenerated, states)
        identity = sparse.diags(1 + zeros.astype(np.int64) % 2, format="csr", dtype=np.int64)
        units = den * (PENALTY - PROPOSAL)
        assert units.denominator == 1 and units > 0
        units = int(units)
        for sign, mat, norm in zip((1,-1), prove.spin_flip_blocks(raw, states, rec),
                                   prove.spin_flip_blocks(identity, states, rec), strict=True):
            if not mat.shape[0]:
                continue
            weights = norm.diagonal()
            assert int(weights.min()) >= 1 and (norm-sparse.diags(weights, dtype=np.int64)).nnz == 0
            parts = []
            n, labels = connected_components(mat, directed=False)
            for component in range(n):
                ix = np.flatnonzero(labels == component)
                local = mat if n == 1 else mat[ix, :][:, ix]
                if len(ix) < 30000:
                    # At this size the standard verifier works directly at the target.
                    target = local + sparse.diags(units*weights[ix], format="csr", dtype=np.int64)
                    parts.append(prove.certify_part(target, scratch))
                else:
                    parts.append(corrected_block(local, weights[ix], units, den, prove.verify_disk_gram, scratch))
            final = mat + units*norm
            assert final.dtype == np.int64
            blocks.append(dict(mask=int(mask), parity=sign, dimension=mat.shape[0],
                               target_sha256=prove.block_fingerprint(final, mask, sign, den),
                               denominator=den, proofs=parts))
            print("verified target", mask, sign, mat.shape[0], flush=True)

    summary = ov.verify(spec, parent, False, sector_observer=observe)
    assert len(blocks) == 16 and sum(b["dimension"] for b in blocks) == summary["total_dimension"] == 184754
    assert F(3,8) + PENALTY/2 == F(15299,40000)
    return dict(energy_lower_per_spin="-15299/40000", old_offset="3/200", target_offset=str(PENALTY),
                gram_proposal_offset=str(PROPOSAL), source_sha256=SOURCE_HASH, gram_source_sha256=GRAM_HASH,
                parent_sha256=spec["parent_sha256"], direct_entries_checked=summary["direct_entries_checked"],
                total_dimension=summary["total_dimension"], blocks=blocks)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--scratch", type=Path, default=None)
    ap.add_argument("--check-assembly", type=Path, metavar="ENERGY_REPORT")
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    existing = json.loads(args.check_assembly.read_text()) if args.check_assembly else None
    result = replay(args.scratch, existing)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
