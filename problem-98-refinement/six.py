"""Check five generating compressions covering the six tests and a full frozen arm."""

from patch import *
from exact import prove

checks = ["123456789-3", "123456789-2", "12345678", "1234689A", "H"]


def main(dest, tmp, t=None, o=None):
    if not __debug__:
        raise RuntimeError("enable assertions")
    d = dict(
        coefficients=jsonload(R / "six.json"),
        inputs=[sha256(p.read_bytes()).hexdigest() for p in paths],
        checks=[],
    )
    fn = prove.verify_disk_gram
    try:
        prove.verify_disk_gram = lambda *a, **kw: fn(*a, **kw, tile=512)
        for tag in checks:
            M, den, w, meta = matrix(tag, t, o, "six.json")
            print("assembled", tag, meta["order"], flush=True)
            result = check(M, den, w, meta, tmp)
            d["checks"].append(result)
            jwrite(dest, d)
            del M
        assert sum(x["order"] for x in d["checks"][:3]) == 92377
        print("positive on all test spaces", flush=True)
    finally:
        prove.verify_disk_gram = fn


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        main(Path(sys.argv[1]), Path(work), *map(Path, sys.argv[2:]))
