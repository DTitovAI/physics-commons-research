"""Check the source matrix through a second representation and both receivers in physical coordinates."""
import argparse
import json
from pathlib import Path

import numpy as np

from forward_core import core


def from_channel_records(path):
    records = json.loads(path.read_text())
    assert records["dimension"] == 11
    maps = []
    for key, ni, no in (("first", 10, 6), ("second", 6, 10)):
        lower = records[key]["lower"]
        live = np.empty((no, no, ni, ni), dtype=object)
        for i, j, b, c in np.ndindex(ni, ni, no, no):
            row, col = sorted((11*i+b, 11*j+c), reverse=True)
            live[b, c, i, j] = lower[row][col]
        maps.append(live.reshape(no**2, ni**2))
    j = maps[1] @ maps[0]
    return j.reshape(10, 10, 10, 10).transpose(2, 0, 3, 1).reshape(100, 100)


def readback(path, channels):
    j = core()
    assert np.array_equal(j, from_channel_records(channels))
    target = np.asarray(j / np.trace(j), dtype=float)
    with np.load(path, allow_pickle=False) as data:
        r = data["rnum"].astype(float)/2**40
        physical = np.kron(np.kron(r, r), r)
        joint = np.zeros((1000, 1000))
        for basis, factor in (("plus", "cplus"), ("minus", "cminus")):
            h = physical @ data[basis]
            c = h @ data[factor]
            joint += c @ c.T + 2.**-21 * (h @ h.T)
    tensor = joint.reshape((10,)*6)
    first = np.trace(tensor, axis1=2, axis2=5).reshape(100, 100)
    second = np.trace(tensor, axis1=1, axis2=4).reshape(100, 100)
    errors = [float(np.linalg.norm(x-target)) for x in (first, second)]
    assert max(errors) < 1e-9
    assert abs(np.trace(joint)-1.) < 1e-9
    return dict(identical_integer_entries=10000, integer_core_trace=int(np.trace(j)),
                published_source_entry=int(j[0, 0])//64,
                first_physical_marginal_residual_before_exact_correction=errors[0],
                second_physical_marginal_residual_before_exact_correction=errors[1])


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--frames", type=Path, default=root/"forward-frames.npz")
    published = root.parent/"problem-99-flagged-sharing/submission/certificate.json"
    local = root.parent/"problem-99/submission/certificate.json"
    parser.add_argument("--channels", type=Path, default=published if published.is_file() else local)
    args = parser.parse_args()
    print(json.dumps(readback(args.frames, args.channels), indent=2))
