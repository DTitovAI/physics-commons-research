"""Reconstruct the rational certificates and compute the physical consequences."""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from overlap_verify import enable, load_json, physical_record, verify
from input_checks import check as check_physical_vacuum
from finite_boxes import check_box, check_simple_energy


ROOT = Path(__file__).resolve().parent
CASES = ("unrestricted", "target-energy", "square-lower", "square-upper", "planar-target", "coupled-positive")


def fingerprint(mask, states, matrix, denominator):
    canonical = matrix.copy()
    canonical.sum_duplicates()
    canonical.eliminate_zeros()
    canonical.sort_indices()
    digest = hashlib.sha256(b"Physics Commons 98 integer magnetization sector v1\0")
    for values in ([mask, denominator, *canonical.shape], states, canonical.indptr,
                   canonical.indices, canonical.data):
        array = np.asarray(values, dtype=">i8")
        digest.update(len(array).to_bytes(8, "big"))
        digest.update(array.tobytes())
    return digest.hexdigest()


def physical_inputs(name):
    spec = load_json(ROOT / (name + ".json"))
    parent_file = ROOT / spec["parent"]
    assert hashlib.sha256(parent_file.read_bytes()).hexdigest() == spec["parent_sha256"]
    parent = load_json(parent_file)
    g = Fraction(spec["coupling"])
    physical = physical_record(parent, g)
    for seed, sides in ((1691, (4, 4, 4)), (3101, (6, 4, 6))):
        assert check_box(spec, sides, seed) == len(spec["terms"])
        if all(op[0] in ("q", "p", "v") for op in physical["operators"]):
            check_simple_energy(physical, g, Fraction(spec.get("interlayer", "9/100")), sides, seed)
    independent = check_physical_vacuum(physical)
    assert independent["physical_vacuum_columns_annihilated"] == 2 ** len(parent["extra"])
    return spec, parent, independent["physical_vacuum_columns_annihilated"]


def certificate_weights(spec, parent):
    return (
        Fraction(spec["coupling"]),
        len(parent["points"]) * Fraction(spec["per_dimer_lift"]),
        Fraction(spec["per_square_penalty"]),
        Fraction(spec["constant_lift"]),
    )


def check_case(name, full, hybrid=False):
    spec, parent, _ = physical_inputs(name)
    sector_hashes = []
    def remember(mask, states, matrix, denominator):
        sector_hashes.append(fingerprint(mask, states, matrix, denominator))
    observed = verify(spec, parent, full=full, sector_observer=remember, hybrid=hybrid)
    archived = load_json(ROOT / (name + "-proof.json"))
    assert archived["full_positivity"] is True
    for key, value in observed.items():
        if key not in ("full_positivity", "blocks"):
            assert value == archived[key], (name, key)
    for record in (archived, observed) if full else (archived,):
        assert all(block["margin"] > 0 for block in record["blocks"])
        assert sum(block["n"] for block in record["blocks"]) == record["total_dimension"]
    if full:
        assert sorted(b["n"] for b in archived["blocks"]) == sorted(b["n"] for b in observed["blocks"])
    parity_status = "recomputed" if full else "archived reports inspected"
    print(f"{name}: integer matrices rebuilt ({observed['total_dimension']} states); "
          f"positivity: {parity_status}", flush=True)
    return sector_hashes, certificate_weights(spec, parent)


def rational_bounds(values):
    g, shift, square, constant = values["unrestricted"]
    assert g > 0 and shift >= 0 and square == constant == 0
    vertical_gap = 1 - Fraction(3, 2) * Fraction(9, 100)
    endpoint = g * vertical_gap / (vertical_gap + shift)
    decimals = 10**6
    rounded = Fraction((decimals * endpoint).__floor__(), decimals)
    gap_at_rounded = vertical_gap - (rounded / g) * (vertical_gap + shift)
    target = Fraction(63, 100)
    # Rotations of every odd layer by identity and the three axial half turns.
    # They preserve in-plane dot products, D and P. Every vertical link has
    # exactly one rotated endpoint on an even periodic stack.
    rotations = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    assert all(x*y*z == 1 for x, y, z in rotations)
    assert tuple(map(sum, zip(*rotations))) == (0, 0, 0)
    ge, de, pe, scalar = values["target-energy"]
    gl, dl, pl, cl = values["square-lower"]
    gu, du, pu, cu = values["square-upper"]
    assert ge == gl == gu == target and de == pe == cl == cu == 0
    assert dl < 0 < pl and pu < 0 < du and scalar > 0
    gp, dp, pp, cp = values["planar-target"]
    assert gp == target and dp < 0 and pp == cp == 0
    assert Fraction(load_json(ROOT / "planar-target.json")["interlayer"]) == 0
    for case in ("unrestricted", "target-energy", "square-lower", "square-upper"):
        assert Fraction(load_json(ROOT / (case+".json")).get("interlayer", "9/100")) == Fraction(9,100)
    alpha = -dp
    h0 = Fraction(9, 100)
    # Write H(g,h)-E_D = D + g B + h V. The planar certificate gives
    # B >= -(1-alpha)*D/target, including for arbitrary states of the stack.
    slope = (1-alpha)/target
    assert slope > 0 and g <= target
    margins = {Fraction(0): alpha, h0: -shift - (target-g)*slope}
    gc, dc, pc, cc = values["coupled-positive"]
    hc = Fraction(load_json(ROOT / "coupled-positive.json")["interlayer"])
    assert gc == target and dc < 0 and pc == cc == 0 and 0 < hc < h0
    margins[hc] = -dc
    if "weak-layer-target" in values:
        gw, dw, pw, cw = values["weak-layer-target"]
        hw = Fraction(load_json(ROOT / "weak-layer-target.json")["interlayer"])
        assert gw == target and pw == cw == 0 and hc < hw < h0
        margins[hw] = -dw
    limits = []
    for h, a in margins.items():
        if a < 0:
            continue
        # The centered three-dimer vertical star gives V >= -3D/2.
        limits.append(h + 2*a/3)
        for other, b in margins.items():
            if other > h and b < 0:
                limits.append(h + (other-h)*a/(a-b))
    interlayer = min(h0, max(limits))
    interlayer_rounded = Fraction((interlayer*decimals).__floor__(), decimals)
    return dict(
        h="9/100", target=str(target), covered_interlayer_interval=["0", "9/100"],
        unrestricted_endpoint=str(endpoint), unrestricted_rounded_down=str(rounded),
        unrestricted_decimal=float(rounded), uniform_gap_at_rounded=str(gap_at_rounded),
        competing_square_ratio_must_exceed=str(-dl / pl),
        competing_square_ratio_must_be_below=str(-du / pu),
        target_ground_energy_per_spin_lower=str(-Fraction(3, 8) - scalar / 2),
        target_ground_energy_per_spin_upper="-3/8",
        target_maximum_gain_per_spin=str(scalar / 2),
        isolated_layer_target_gap_coefficient=str(alpha),
        isolated_layer_stable_through=str(1/slope),
        target_triplet_energy_lower_bounds={str(h): str(a) for h,a in sorted(margins.items())},
        target_proven_interlayer_endpoint=str(interlayer),
        target_proven_interlayer_rounded_down=str(interlayer_rounded),
        competing_vertical_pair_ratio_must_exceed=str(alpha/(2*h0)),
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true", help="repeat every integer Gram check")
    parser.add_argument("--hybrid-gram", action="store_true",
                        help="split off large Gram coefficients in the largest blocks")
    parser.add_argument("--report", type=Path)
    parser.add_argument("--record-fingerprints", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with Python assertions enabled")
    enable()
    cases = CASES + (("weak-layer-target",) if (ROOT / "weak-layer-target.json").is_file() else ())
    checked = {name: check_case(name, args.full, args.hybrid_gram) for name in cases}
    hashes = {name: row[0] for name, row in checked.items()}
    if args.record_fingerprints:
        args.record_fingerprints.write_text(json.dumps(hashes, indent=2) + "\n")
    else:
        assert hashes == load_json(ROOT / "matrix-fingerprints.json")
    values = {name: row[1] for name, row in checked.items()}
    result = dict(
        **rational_bounds(values),
        archived_positivity_reports_complete=True,
        checks_performed=[
            "parent file digests, physical vacuum and lattice identities",
            "finite-volume correction sums and independent physical matrix-entry samples",
            "integer magnetization-sector matrices rebuilt",
            ("sector fingerprints recorded" if args.record_fingerprints
             else "all sector fingerprints compared to the published reference"),
            "archived positivity-report dimensions and positive margins inspected",
            *(["positive definiteness recomputed for every block"] if args.full else []),
            "rational interval, gap, energy and occupation bounds evaluated",
        ],
        positivity_recomputed=args.full,
        replay_mode=("recompute every positivity block" if args.full else "rebuild integer matrices and inspect the full positivity reports"),
        all_integer_blocks_recomputed=args.full,
    )
    payload = json.dumps(result, indent=2)
    if args.report:
        args.report.write_text(payload + "\n")
    print(payload)


if __name__ == "__main__":
    main()
