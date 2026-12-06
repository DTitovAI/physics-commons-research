"""Probe the target energy directly, without a triplet-count restriction."""

from audit_guide import *
from at_target import fix_target


def run(stem, snap, seed, dest):
    m, x = reconstruct(stem, snap, seed)
    m, x = fix_target(m, x, True)
    x[0] = -0.016
    y = fit(m, x, 320, dest, 22.0, 1.0, 170, 43)
    print("trial lower bound relative to dimer energy, per dimer", y[0], flush=True)
    for bl in m.bl:
        bl.aux[0].coeff = m.qcoeff(y)
    jwrite(dest.with_suffix(".eigs"), examine.examine(m, y))


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
