"""Rebuild every rounded overlap coefficient from the saved search output."""
import gzip
import hashlib
import json
from fractions import Fraction
from math import lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def main():
    with gzip.open(ROOT / "search-inputs.json.gz", "rt", encoding="utf-8") as handle:
        snapshots = json.load(handle)
    for name, snap in snapshots.items():
        cert = json.loads((ROOT / (name + ".json")).read_text())
        if name == "unrestricted":
            delta, *weights = snap["vector"]
            assert Fraction(round((snap["base"] + delta) * 1_000_000), 1_000_000) == Fraction(cert["coupling"])
            if "gauge_indices" in snap:
                adjusted = json.loads((ROOT / cert["parent"]).read_text())
                source = ROOT / adjusted["gauge_parent"]
                assert hashlib.sha256(source.read_bytes()).hexdigest() == adjusted["gauge_parent_sha256"]
                parent = json.loads(source.read_text())
                before = parent["rational_certificate"]
                after = adjusted["rational_certificate"]
                grid = lcm(before["denominator"], 100_000_000)
                assert after["denominator"] == grid
                nums = [v * (grid // before["denominator"]) for v in before["numerators"]]
                for index, weight in zip(snap["gauge_indices"], snap["gauge_weights"], strict=True):
                    assert parent["operators"][index][0] in {"tt2", "jordan", "hop"}
                    nums[index] += round(weight * 100_000_000) * (grid // 100_000_000)
                assert nums == after["numerators"]
        else:
            weights = snap["weights"]
            assert Fraction(cert["coupling"]) == Fraction(63, 100)
        assert snap["groups"] == cert["groups"] and snap["bonds"] == cert["bonds"]
        assert snap.get("masks", []) == cert["square_masks"]
        assert Fraction(str(snap.get("penalty", 0))) == Fraction(cert["per_square_penalty"])
        dimers = sum(len(group) == 2 for group in cert["groups"])
        if name == "unrestricted":
            assert dimers * Fraction(cert["per_dimer_lift"]) > max(0, -Fraction(str(snap["margin"])))
        elif name == "target-energy":
            assert not snap["normalized"] and Fraction(cert["constant_lift"]) > -Fraction(str(snap["floor"]))
        elif name in ("planar-target", "coupled-positive", "weak-layer-target"):
            assert snap["normalized"] and -dimers * Fraction(cert["per_dimer_lift"]) < Fraction(str(snap["floor"]))
        assert len(weights) == len(snap["terms"])
        rounded = []
        for weight, term in zip(weights, snap["terms"]):
            numerator = round(weight * cert["denominator"])
            if numerator:
                rounded.append([numerator, *term])
        assert rounded == cert["terms"]
        print(name, len(rounded), "rounded orbit differences reproduced")


if __name__ == "__main__":
    main()
