"""Check two-copy extendibility on the singular rank-80 face of the 10 by 10 core.

The input NPZ contains proposed bases and Cholesky factors. Its numerical origin
is irrelevant. Integer ranks, rational projectors, residuals and a right-inverse
bound are checked here. All real matrices in the certificate are exact dyadics.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from flint import fmpz_mat, fmpq_mat
from scipy import linalg

here = Path(__file__).resolve().parent
from forward_core import core

N = 10
DELTA = 2.0 ** -21
GRID = 2 ** 50
RADIX = 2 ** 19
TINY = 1e-100
USE_INTEGER_DOTS = False


def norm(x):
    # Upper Frobenius bound. Every array below has < 2^26 entries, so even
    # sequential positive summation incurs < 2e-8 relative error in binary64.
    assert x.size < 2 ** 26
    return float(np.linalg.norm(x)) * 1.000001 + TINY


def up(x):
    return float(x) * (1.0 + 1e-12) + TINY


def digits(x):
    largest = float(np.max(np.abs(x)))
    if largest == 0:
        return 1., [np.zeros_like(x)], 0.
    scale = math.ldexp(1., math.frexp(largest)[1])
    rem = x / scale
    chunks = []
    for _ in range(3):
        rem = rem * RADIX
        chunk = np.trunc(rem)
        chunks.append(chunk)
        rem = rem - chunk
    # Multiplication by powers of two and subtraction of a same-sign integer
    # part are exact. Digits have absolute value strictly less than RADIX.
    return scale, chunks, up(math.sqrt(x.size) * scale / RADIX ** 3)


def product(a, b):
    """Binary64 centre and a rigorous Frobenius error via exact integer dots."""
    assert a.ndim == b.ndim == 2 and a.shape[1] == b.shape[0]
    assert a.shape[1] * RADIX ** 2 < 2 ** 53
    sa, aa, ea = digits(a)
    sb, bb, eb = digits(b)
    if USE_INTEGER_DOTS:
        aa = [np.ascontiguousarray(digit, dtype=np.int64) for digit in aa]
        bb = [np.ascontiguousarray(digit.T, dtype=np.int64) for digit in bb]
    result = np.zeros((a.shape[0], b.shape[1]))
    part_norm = 0.
    for i, left in enumerate(aa):
        for j, right in enumerate(bb):
            # Every product and every possible partial sum is an exactly
            # representable integer. The last multiplication is by a binary power.
            if USE_INTEGER_DOTS:
                exact = np.einsum("ik,jk->ij", left, right, optimize=False).astype(float)
            else:
                exact = left @ right
            part = exact * (sa * sb / RADIX ** (i + j + 2))
            part_norm += norm(part)
            result += part
    err = ea * norm(b) + eb * norm(a) + ea * eb + 8e-15 * part_norm
    return result, up(err)


def add(a, b, scale=1.):
    # Used only with exactly representable binary power scale.
    return a + scale * b, up(6e-16 * (norm(a) + abs(scale) * norm(b)))


def subnorm(a, b):
    c, e = add(a, b, -1.)
    return up(norm(c) + e)


def orth_error(x):
    g, e = product(x.T, x)
    return up(subnorm(g, np.eye(g.shape[0])) + e)


def as_z(x):
    return fmpz_mat([[int(v) for v in row] for row in x])


def round_q(qmatrix):
    numer, denom = qmatrix.numer_denom()
    den = int(denom)
    assert den > 0
    out = np.array([[(2 * int(v) * GRID + den) // (2 * den) for v in row]
                    for row in numer.tolist()], dtype=float)
    assert np.max(np.abs(out)) < 2 ** 53
    return out / GRID, up(math.sqrt(out.size) / (2 * GRID))


def parity(x):
    return x.reshape(10, 10, 10, -1).swapaxes(1, 2).reshape(x.shape)


def integer_face(kernel, sign):
    # Coordinates of symmetric or alternating tensors in the two receiver slots.
    rows = np.kron(kernel.T, np.eye(10, dtype=object)).reshape(200, 10, 10, 10)
    pairs = [(a, b) for a in range(10) for b in range(a, 10)
             if a != b or sign == 1]
    cols = [rows[:, :, a, b] if a == b else rows[:, :, a, b] + sign * rows[:, :, b, a]
            for a, b in pairs]
    return as_z(np.stack(cols, axis=-1).reshape(200, -1)).rank()


def exact_data(rnum):
    j = as_z(core())
    assert j == j.transpose()
    trace = sum(int(j[i, i]) for i in range(100))
    assert trace > 0
    ker, dim = j.nullspace()
    assert dim == 20 and j.rank() == 80
    columns = [[int(ker[i, a]) for i in range(100)] for a in range(dim)]
    primitive = [[v // math.gcd(*col) for v in col] for col in columns]
    k0 = as_z(primitive).lll().transpose()
    assert j * k0 == fmpz_mat(100, 20) and k0.rank() == dim
    ranks = [integer_face(np.array(k0.tolist(), dtype=object), s) for s in (1, -1)]
    assert ranks == [200, 180]
    # r is the dyadic inverse change of coordinates. t is evaluated exactly.
    R = as_z(rnum)
    t = fmpq_mat(R).inv() * 2 ** 40
    tn, td = t.numer_denom()
    tt = as_z(np.kron(np.array(tn.tolist(), dtype=object),
                      np.array(tn.tolist(), dtype=object)))
    jt, ej = round_q(fmpq_mat(tt * j * tt.transpose()) / (int(td) ** 4 * trace))
    rt = np.array(R.transpose().tolist(), dtype=object)
    k = fmpq_mat(as_z(np.kron(rt, rt)) * k0)
    pk, ep = round_q(k * (k.transpose() * k).inv() * k.transpose())
    return jt, ej, pk, ep, ranks


def frame_bound(fields):
    chunks = []
    total_err = 0.
    for v in fields:
        stack = v.reshape(800, -1)
        a, err = product(stack, stack.T)
        total_err += err
        chunks.append(a.reshape(10, 80, 10, 80).transpose(0, 2, 1, 3).reshape(100, 6400))
    k = np.vstack(chunks)
    m, em = product(k.T, k)
    em = up(em + total_err * (2 * norm(k) + total_err))
    m = m.reshape(80, 80, 80, 80)
    i, j = np.triu_indices(80)
    w = np.where(i == j, 1., np.sqrt(2.))
    gram = np.empty((len(i), len(i)))
    for a in range(0, len(i), 48):
        l, h = i[a:a+48, None], j[a:a+48, None]
        first = m[l, i[None, :], h, j[None, :]]
        second = m[l, j[None, :], h, i[None, :]]
        gram[a:a+48] = (first + second) * (0.5 * w[a:a+48, None] * w[None, :])
    # Each of the two index selections has no repeated entries. Its prefactor
    # has absolute value at most one. A factor of three covers both selections
    # even for nonsymmetric roundoff. Symmetrization is contractive.
    gram = (gram + gram.T) * .5
    eg = up(3 * em + 2e-14 * norm(m))
    del m, k
    centred = gram.copy()
    centred.flat[::len(i)+1] -= 2.
    factor = np.tril(linalg.cholesky(centred, lower=True, check_finite=True))
    reconstruction, ec = product(factor, factor.T)
    err = up(eg + ec + subnorm(centred, reconstruction) +
             6e-16 * (norm(gram) + 2 * math.sqrt(len(i))))
    assert err < .1, (err, eg, ec, subnorm(centred, reconstruction),
                       float(np.max(np.abs(centred-reconstruction))))
    return err


def check(path):
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    with np.load(path, allow_pickle=False) as data:
        rnum, v = data["rnum"], data["support"]
        bases = [data["plus"], data["minus"]]
        factors = [data["cplus"], data["cminus"]]
    assert rnum.shape == (10, 10) and rnum.dtype == np.dtype('int64')
    assert np.max(np.abs(rnum)) < 2 ** 53
    assert v.shape == (100, 80)
    assert [a.shape for a in bases] == [(1000, 350), (1000, 270)]
    assert [a.shape for a in factors] == [(350, 350), (270, 270)]
    assert all(a.dtype == np.dtype('float64') and np.isfinite(a).all() and
               np.max(np.abs(a)) < 100 for a in [v] + bases + factors)
    r = rnum.astype(float) / 2 ** 40
    jt, ej, pk, ep, ranks = exact_data(rnum)
    _, u = linalg.eigh(pk)
    khat = u[:, -20:]
    pk_k, e = product(pk, khat)
    ek = up(subnorm(pk_k, khat) + e + ep * norm(khat))
    assert orth_error(khat) < 1e-8 and ek < 1e-9
    pk_v, e = product(pk, v)
    ev = up(norm(pk_v) + e + ep * norm(v))
    assert orth_error(v) < 1e-8 and ev < 1e-9
    # K = P_kernel khat and Y = (I-P_kernel)v span their exact subspaces.
    # Both khat and v have operator norm < 1.01.
    all_fields, errors, gap_checks = [], [], []
    candidate_marginal = np.zeros((80, 80))
    marginal_error = 0.
    for h, cin, sign, rank in zip(bases, factors, (1, -1), ranks):
        assert np.array_equal(h, sign * parity(h))
        assert orth_error(h) < 1e-8
        a = np.kron(khat.T, np.eye(10))
        a = .5 * (a + sign * parity(a.T).T)
        ea = up(ek + 2e-15 * math.sqrt(10.) * norm(khat))
        left, sv, right = linalg.svd(a, full_matrices=False, check_finite=True)
        left = left[:, :rank]
        right = right[:rank].T
        assert orth_error(left) < .001 and orth_error(right) < .001
        ar, e1 = product(a, right)
        test, e2 = product(left.T, ar)
        sv_error = up(subnorm(test, np.diag(sv[:rank])) + e2 + 1.01 * e1 + 1.01 ** 2 * ea)
        assert (sv[rank-1] - sv_error) > .25 * 1.01 ** 2
        # Rank(A) is fixed by exact integer arithmetic. All its nonzero singular
        # values exceed 1/4 by compression onto these two nearly isometric frames.
        ah, e = product(a, h)
        eh = up(4 * (norm(ah) + e + ea * norm(h)))
        # B = orthogonal projection of h onto parity-sign joint allowed subspace.
        assert eh < 1e-8
        vh, e1 = product(v.T, h.reshape(100, -1))
        reshaped = vh.reshape(80, 10, -1).transpose(1, 0, 2).reshape(10, -1)
        w, e2 = product(r, reshaped)
        w = w.reshape(10, 80, -1)
        ew = up(e2 + norm(r) * (e1 + ev * norm(h) + (1.01 + ev) * eh))
        all_fields.append(w)
        errors.append(up((2 * norm(w) + ew) * ew))
        gap_checks.append(dict(sign=sign, rows=rank, sigma_lower=0.25,
                               basis_error=eh, field_error=ew))
        # The exact starting block cin cin^T + DELTA I is at least DELTA I.
        wc, ewc = product(w.reshape(800, -1), cin)
        packed = wc.reshape(10, 80, -1).transpose(1, 0, 2).reshape(80, -1)
        gc, egc = product(packed, packed.T)
        egc = up(egc + (2 * norm(packed) + ewc) * ewc)
        wp = w.transpose(1, 0, 2).reshape(80, -1)
        gw, egw = product(wp, wp.T)
        piece, epiece = add(gc, gw, DELTA)
        candidate_marginal, eadd = add(candidate_marginal, piece)
        gb, egb = product(cin, cin.T)
        block_frob = up(norm(gb) + egb + DELTA * math.sqrt(cin.shape[0]))
        marginal_error = up(marginal_error + egc + DELTA * egw + epiece + eadd +
                            errors[-1] * block_frob)
    jv, e1 = product(jt, v)
    target, e2 = product(v.T, jv)
    et = up(e2 + 1.01 * e1 + 1.01 ** 2 * ej +
            (2.02 + ev) * ev * (norm(jt) + ej))
    residual = up(subnorm(target, candidate_marginal) + et + marginal_error)
    operator_error = up(sum(errors))
    assert operator_error < .05
    err = frame_bound(all_fields)
    # sigma_min(exact marginal map) >= sqrt(2-err) - operator_error > 1.
    assert 2 - err > (1 + operator_error) ** 2
    assert residual < DELTA
    return dict(dot_arithmetic="signed_int64" if USE_INTEGER_DOTS else "integer_dots_in_binary64",
                core_rank=80, symmetric_face=350, antisymmetric_face=270,
                face_checks=gap_checks, gram_shift=2, gram_error=err,
                marginal_operator_error=operator_error, minimum_singular_value_above=1,
                candidate_margin=DELTA, marginal_residual_upper=residual,
                correction_frobenius_upper=residual,
                positive_margin_after_correction_lower=(DELTA-residual)*(1-1e-12),
                exact_two_receiver_extension=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate", nargs="?", type=Path, default=here / "forward-frames.npz")
    parser.add_argument("--integer-products", action="store_true",
                        help="Use signed 64-bit integer contractions for every digit product")
    args = parser.parse_args()
    USE_INTEGER_DOTS = args.integer_products
    print(json.dumps(check(args.certificate), indent=2))
