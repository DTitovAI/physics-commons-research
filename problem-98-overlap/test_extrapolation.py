"""Check a negative local expectation at 0.63 for a fixed redistribution."""
import argparse
import gzip
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh

from overlap_verify import enable, load_json, verify


ROOT = Path(__file__).resolve().parent


def exact_expectation(matrix, vector):
    degree = int(np.max(np.diff(matrix.indptr)))
    assert degree * int(abs(matrix.data).max()) * int(np.abs(vector).max()) < 1 << 62
    image = matrix @ vector
    return sum(int(a) * int(b) for a, b in zip(vector, image))


class FoundWitness(Exception):
    pass


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--certificate", type=Path, default=ROOT / "unrestricted.json")
    cli.add_argument("--witness", type=Path, default=ROOT / "target-local-vector.json.gz")
    cli.add_argument("--discover", action="store_true")
    args = cli.parse_args()
    spec = load_json(args.certificate)
    target = dict(spec, coupling="63/100", per_dimer_lift="0", constant_lift="0")
    assert Fraction(target["per_square_penalty"]) == 0
    if args.discover:
        witness = {}
    else:
        witness = json.loads(gzip.decompress(args.witness.read_bytes()))
    enable()

    def inspect(mask, states, matrix, denominator):
        if args.discover:
            value, columns = eigsh(
                matrix.astype(float) / denominator, which="SA", k=1, ncv=32,
                v0=np.random.default_rng(562 + mask).standard_normal(len(states)), tol=1e-8,
            )
            if value[0] >= -1e-7:
                return
            col = columns[:, 0]
            vec = np.rint(col * (4096 / np.max(np.abs(col)))).astype(np.int64)
        elif mask == witness["mask"]:
            vec = np.asarray(witness["coefficients"], dtype=np.int64)
            assert len(vec) == len(states)
        else:
            return
        numerator = exact_expectation(matrix, vec)
        if args.discover and numerator >= 0:
            return
        assert numerator < 0
        value = str(Fraction(numerator, denominator))
        if args.discover:
            data = dict(mask=mask, coefficients=vec.tolist(), unnormalized_expectation=value)
            payload = (json.dumps(data, separators=(",", ":")) + "\n").encode()
            args.witness.write_bytes(gzip.compress(payload, mtime=0))
        else:
            assert value == witness["unnormalized_expectation"]
        print("Negative local expectation", value, "in sector", mask, "of dimension", len(vec))
        raise FoundWitness

    try:
        verify(target, load_json(args.certificate.parent / spec["parent"]), False, inspect)
    except FoundWitness:
        return
    raise ValueError("No negative local witness was verified")


if __name__ == "__main__":
    main()
