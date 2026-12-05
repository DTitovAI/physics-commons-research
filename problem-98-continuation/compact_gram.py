"""One exact integer product for a rational Gram certificate.

Floating Cholesky supplies a proposal only. A power-of-two factor grid is
chosen so the sum of absolute products for any pair of rows fits exactly
in binary64. The Gershgorin test then uses only integer arithmetic.
"""
import numpy as np
from scipy.linalg.lapack import dpotrf
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import eigsh, ArpackNoConvergence
from verify_mixed import gram_check,blocked_gram


def quantized_factor(mat, power, shift):
    n = mat.shape[0]
    raw = np.zeros((n, n), dtype=np.float64, order='F')
    entries = mat.tocoo()
    raw[entries.row, entries.col] = entries.data.astype(float) / (1 << power)
    del entries
    raw.flat[::n+1] -= shift
    candidate, info = dpotrf(raw, lower=1, clean=0, overwrite_a=True)
    del raw
    if info:
        return None
    bits = 27
    limit = 1 << 52
    packed = np.empty((n, n), dtype=np.int32)
    for start in range(0, n, 96):
        end = min(n, start+96)
        batch = np.rint(candidate[start:end, :end] * (1 << bits))
        batch[np.arange(end)[None, :] > np.arange(start,end)[:, None]] = 0
        assert np.isfinite(batch).all() and np.max(abs(batch)) < (1 << 30)
        # Each partial squared norm is a sum of nonnegative integers. If
        # the computed sum is below 2^52 then all additions and products
        # were exact. A sum crossing this boundary cannot round back below it.
        assert np.max(np.sum(batch*batch,axis=1)) < limit
        packed[start:end, :end] = batch
        packed[start:end, end:] = 0
    return packed, bits


def check_factor(mat, power, parts, verbose):
    lower,bits = parts
    n = mat.shape[0]
    grid = 2*bits-power
    assert grid >= 0 and (int(abs(mat.data).max()) << grid) < (1 << 54)
    sums = np.zeros(n, dtype=np.int64)
    diagonal = np.zeros(n, dtype=np.int64)
    tile = 640
    for j in range(0,n,tile):
        je=min(n,j+tile)
        right=np.ascontiguousarray(lower[j:je,:je],dtype=np.float64)
        for i in range(j,n,tile):
            ie=min(n,i+tile)
            left=right if i==j else np.ascontiguousarray(lower[i:ie,:je],dtype=np.float64)
            # Cauchy--Schwarz and the verified row norms bound the sum of
            # *absolute* products by 2^52, including any intermediate sums.
            gram=(left @ right.T).astype(np.int64)
            residual=(mat[i:ie,j:je].toarray() << grid)-gram
            absolute=np.abs(residual)
            if int(absolute.max(initial=0))*(n+2) >= (1<<62):
                return None
            sums[i:ie]+=absolute.sum(axis=1)
            if i!=j:
                sums[j:je]+=absolute.sum(axis=0)
            else:
                diagonal[i:ie]=residual.diagonal()
        if verbose and j%(tile*12)==0:
            print('exact Gram columns',je,'of',n,flush=True)
    margin=int((2*diagonal-sums).min())
    if margin<=0:
        return None
    return dict(n=n,method='integer_gram',margin=margin,scale_power=62-grid,
                factor='single_exact_dot',factor_bits=bits)


def verify_block(mat, verbose=True):
    if mat.shape[0]<2500:
        return gram_check(mat)
    permutation = reverse_cuthill_mckee(mat, symmetric_mode=True)
    arranged = mat[permutation,:][:,permutation]
    power=int(abs(arranged.data).max()).bit_length()+2
    shifts=(1/32768,1/65536,1/131072,1/262144)
    if mat.shape[0]>=12000:
        # Skip expensive Cholesky proposals at clearly oversized shifts.
        # The estimate only chooses proposals. Acceptance uses the integer test.
        try:
            start=np.random.default_rng(98).standard_normal(mat.shape[0])
            low=eigsh(arranged.astype(float)/(1<<power),k=1,which='SA',v0=start,
                      return_eigenvectors=False,tol=6e-5,maxiter=900)[0]
            shifts=tuple(x for x in shifts if x<1.01*low) or shifts
            if mat.shape[0]>=20000 and low<2.2e-5:
                # The finer 31-bit integer grid tolerates a smaller gap.
                for shift in (1/131072,1/524288,1/2097152,1/8388608):
                    if shift<1.01*low:
                        fine=blocked_gram(arranged,power,shift)
                        if fine is not None and fine['margin']>0:
                            return fine
        except ArpackNoConvergence:
            pass
    for shift in shifts:
        parts=quantized_factor(arranged,power,shift)
        if parts is None:
            continue
        result=check_factor(arranged,power,parts,verbose)
        del parts
        if result:
            return result
    return gram_check(mat)
