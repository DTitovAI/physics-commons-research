"""Deterministically regenerate the proof inputs without a matrix cache."""

from pathlib import Path
from fractions import Fraction as F
from tempfile import TemporaryDirectory
import argparse, sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "problem-98-correlations"))
from coordinates import coordinates
from pencil import jsonload, jwrite
from freeze_correlations import freeze
from motifs import motifs


def pin(snap, out, amount):
    d = jsonload(snap)
    assert d["parents"] == ["cache"] and d["h"] == 0.09
    with TemporaryDirectory() as t:
        stem = Path(t)
        m, x = coordinates(stem, d)
        if d.get("mode") == "walls":
            assert d["goal"] == 0.63 and d["masks"] == motifs(
                m.mods[0].raw, "walls"
            ) == [15, 60]
            freeze(stem, snap, out, -amount, replace_g=F(63, 100), prebuilt=(m, x))
            fp = out / "bulk.json"
            r = jsonload(fp)
            r.update(
                square_masks=d["masks"],
                per_square_penalty=str(F(str(d["charge"]))),
                motif=d["mode"],
            )
            jwrite(fp, r)
        else:
            assert "mode" not in d and d["products"] == "full"
            freeze(stem, snap, out, amount, prebuilt=(m, x))


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("snap", type=Path)
    a.add_argument("folder", type=Path)
    a.add_argument("amount", type=F)
    r = a.parse_args()
    pin(r.snap, r.folder, r.amount)
