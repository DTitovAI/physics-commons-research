"""Recontract the archived planar trial and test the sharp open-trimer obstruction."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def check():
    dirs = (HERE.parent / "problem-98-sparse-dimers",
            HERE.parents[1] / "research-2026-12-05" / "problem-98-sparse-dimers")
    prior = next(p for p in dirs if (p / "planar-tile.json.gz").is_file())
    sys.path.insert(0, str(prior))
    from verify_separation import quotient, small_tile_check, enclosure
    small_tile_check()
    with gzip.open(prior / "planar-tile.json.gz", "rt") as f:
        raw = json.load(f)
    assert (raw["width"], raw["height"]) == (4,24)
    ratio = quotient(raw)
    ref = json.loads((prior / "separation_verdict.json").read_text())
    assert enclosure(ratio) == ref["plane_ratio"]
    # End-pair spin two, total spin one. Each end is equivalent, and
    # (J_tot^2 - J_end^2 - T_middle^2)/2 is the two-bond sum.
    trimer = F(1*(1+1)-2*(2+1)-1*(1+1), 2)
    assert trimer == -3
    g, h = F(63,100), F(9,100)
    c = ratio*(1 + h*trimer/2)
    assert F(0) < c < g
    boundaries = {name: enclosure((c-(1-f)*g)/f)
                  for name, f in (("ribbon", F(1,4)), ("square",F(1,3)))}
    return dict(plane_ratio=enclosure(ratio), open_trimer_exchange=str(trimer),
                full_plane_separate_column_ceiling=enclosure(c), seam_ceilings=boundaries)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(check(), indent=2))
