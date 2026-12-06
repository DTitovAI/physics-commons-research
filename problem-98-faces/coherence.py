"""Candidate generator for partial dephasing of a marked cluster. No validation by floats."""

from faces import *


def modify(bl, mask, rho):
    yes = (bl.pat & mask) == mask
    changed = yes[bl.row] ^ yes[bl.col]
    bl.base[changed] *= rho
    bl.slope[changed] *= rho
    bl.v[changed[bl.dst]] *= rho
    for op in bl.aux:
        idx, dst, w = op.z
        w[changed[dst]] *= rho


def run():
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--snap", type=Path, required=True)
    p.add_argument("--mask", type=int, default=380)
    p.add_argument("--rho", type=float, default=0.6)
    p.add_argument("--nu", type=float, default=32)
    p.add_argument("--steps", type=int, default=48)
    p.add_argument("--limit", type=int, default=160)
    p.add_argument("--iters", type=int, default=190)
    p.add_argument("--audit", action="store_true")
    a = p.parse_args()
    mask = a.mask
    m, x = setup_target(a.stem, a.snap, [mask], 0.0)
    d = jsonload(a.snap)
    if d.get("coherence") != a.rho or d.get("masks") != [mask]:
        x[0] = 0.0
    for bl in m.bl:
        modify(bl, mask, a.rho)
    m.raw.update(mode="coherence", coherence=a.rho)
    if a.audit:
        print(x[0], flush=True)
        jwrite(a.out, examine.examine(m, x))
    else:
        fit(m, x, a.iters, a.out, a.nu, 1.0, a.limit, a.steps)


if __name__ == "__main__":
    run()
