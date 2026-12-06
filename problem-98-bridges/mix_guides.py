"""Take a convex average of numerical proposals before rational rounding."""

from pathlib import Path
import json, sys, gzip


def mix(files):
    data = [json.loads(gzip.decompress(s.read_bytes())) for s in files]
    keys = "base parents portions order center h products quadratic_part qscale".split()
    out = {k: data[0][k] for k in keys}
    assert all(all(d[k] == v for k, v in out.items()) for d in data)
    out["vector"] = [
        sum(t) / len(t) for t in zip(*(d["vector"] for d in data), strict=True)
    ]
    out["averaged_iterations"] = [d["iteration"] for d in data]
    return out


if __name__ == "__main__":
    d = mix(list(map(Path, sys.argv[2:])))
    print(d["averaged_iterations"], d["base"] + d["vector"][0])
    Path(sys.argv[1]).write_bytes(
        gzip.compress((json.dumps(d, separators=(",", ":")) + "\n").encode(), mtime=0)
    )
