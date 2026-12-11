"""An integer Gram test with eight extra fractional bits in each factor entry."""

from contextlib import ExitStack
from pathlib import Path
import tempfile
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse.csgraph import reverse_cuthill_mckee
from cells import prove
from bounded_gram import split_rows, exact_gram

UNIT = 256


def quantize(values):
    if not np.all(np.isfinite(values)) or np.max(np.abs(values)) >= 2**30:
        raise ArithmeticError("proposal outside factor storage range")
    coarse=np.rint(values).astype(np.int32)
    fine=(np.rint(UNIT*values).astype(np.int64) - UNIT*coarse.astype(np.int64)).astype(np.int16)
    assert np.max(np.abs(fine)) <= UNIT//2
    return coarse,fine


def prepare(coarse,fine):
    return split_rows(coarse),np.asarray(fine,dtype=np.float64,order="C")


def cross(coarse,fine):
    _,small,cols,tail=coarse
    result=(small@fine.T).astype(np.int64)
    if tail is not None:
        result+=(tail @ fine[:,cols].astype(np.int64).T)
    return result


def lower_gram(left,right):
    """Entrywise floor of (C+R/256)(E+S/256)^T in integer units."""
    a,r=left
    b,s=right
    large=exact_gram(a,b)
    extra=cross(a,s)+cross(b,r).T
    tiny=(r@s.T).astype(np.int64)
    assert np.max(np.abs(extra)) < 2**48 and np.max(np.abs(tiny)) < 2**31
    return large + (UNIT*extra + tiny)//(UNIT*UNIT)


def read(streams,rows,width):
    arrays=[]
    for target,dtype in zip(streams,(np.int32,np.int16),strict=True):
        target.seek(0)
        q=np.fromfile(target,dtype=dtype,count=rows*width)
        assert len(q)==rows*width
        arrays.append(q.reshape(width,rows).T)
    return prepare(*arrays)


def certify(matrix, directory, shift, bits=31, tile=512):
    """Return a rigorous signed lower margin. The caller tests its sign."""
    assert __debug__ and matrix.dtype==np.int64 and matrix.shape[0]==matrix.shape[1]
    assert (matrix-matrix.T).nnz==0 and 8<=tile<=512
    n=matrix.shape[0]
    assert n<=40000
    order=reverse_cuthill_mckee(matrix,symmetric_mode=True)
    a=matrix[order,:][:,order].tocsr()
    largest=max(abs(int(a.data.min())),abs(int(a.data.max())))
    grid=2*bits-(largest.bit_length()+2)
    assert grid>=0 and largest*(1<<grid)<2**60 and 0<shift<2*bits
    reserve=1<<(2*bits-shift)
    sums=np.zeros(n,dtype=np.int64)
    diagonal=np.zeros(n,dtype=np.int64)
    norm_bound=np.zeros(n,dtype=np.int64)
    starts=list(range(0,n,tile))
    with ExitStack() as files:
        panels=[tuple(files.enter_context((Path(directory)/f"{j}.{e}").open("w+b")) for e in ("high","low"))
                for j in starts]
        for jj,j in enumerate(starts):
            stop=min(n,j+tile)
            width=stop-j
            before=read(panels[jj],width,j) if j else None
            for ii in range(jj,len(starts)):
                i=starts[ii]
                end=min(n,i+tile)
                panel=a[i:end,j:stop].toarray()<<grid
                if j:
                    left=before if i==j else read(panels[ii],end-i,j)
                    panel-=lower_gram(left,before)
                    del left
                if i==j:
                    shifted=panel.copy()
                    shifted.flat[::width+1]-=reserve
                    pivot=cholesky(shifted.astype(float),lower=True,check_finite=False)
                    coarse,fine=quantize(np.tril(pivot))
                else:
                    proposal=solve_triangular(pivot,panel.T.astype(float),lower=True,check_finite=False)
                    coarse,fine=quantize(proposal.T)
                ceil=(np.abs(coarse.astype(np.int64))+4095)>>12
                assert n*(2**18+1)**2 < 2**62
                norm_bound[i:end]+=np.einsum("ij,ij->i",ceil,ceil)
                assert int(norm_bound[i:end].max())<2**36
                # Every coarse row has squared norm below 2^60. Each fine row
                # has squared norm at most n*128^2 < 2^30. Cauchy-Schwarz
                # bounds every absolute coarse/fine dot by 2^45, so binary64
                # sums of these integer operands are exact in any reduction order.
                now=prepare(coarse,fine)
                if i==j:
                    current=now
                panel-=lower_gram(now,current)
                for f,chunk in zip(panels[ii],(coarse,fine),strict=True):
                    f.seek(0,2)
                    np.ascontiguousarray(chunk.T).tofile(f)
                absolute=np.abs(panel)
                assert int(absolute.max())*(n+2)<2**61
                sums[i:end]+=absolute.sum(axis=1)
                if i==j:
                    diagonal[i:end]=panel.diagonal()
                else:
                    sums[j:stop]+=absolute.sum(axis=0)
            if jj%20==0:
                print("fine Gram",stop,"/",n,flush=True)
    recorded=int((2*diagonal-sums).min())
    # Two integer floors per entry overestimate its true residual by <2.
    # Its true diagonal-dominance margin is therefore at least this value.
    return dict(order=n,grid=grid,shift=shift,factor_bits=bits,fractional_bits=8,
                recorded_row_margin=recorded,floor_error_allowance=2*n,margin=recorded-2*n)


def controls():
    from scipy import sparse
    rng=np.random.default_rng(1648)
    c=rng.integers(-1000000,1000001,size=(5,97),dtype=np.int32)
    d=rng.integers(-1000000,1000001,size=(7,97),dtype=np.int32)
    c[0,0]=2**27
    d[0,0]=-(2**28)
    r=rng.integers(-128,129,size=c.shape,dtype=np.int16)
    s=rng.integers(-128,129,size=d.shape,dtype=np.int16)
    actual=lower_gram(prepare(c,r),prepare(d,s))
    ref=((UNIT*c.astype(object)+r)@(UNIT*d.astype(object)+s).T)//(UNIT**2)
    assert np.array_equal(actual,ref)
    basis=rng.integers(-15,16,(24,16),dtype=np.int64)
    mat=sparse.csr_matrix(basis@basis.T+3*np.eye(24,dtype=np.int64))
    with tempfile.TemporaryDirectory() as tmp:
        assert certify(mat,tmp,shift=16,tile=8)["margin"]>0
        try:
            ans=certify(mat-4*sparse.eye(24,format="csr",dtype=np.int64),tmp,shift=16,tile=8)
        except np.linalg.LinAlgError:
            ans={"margin":0}
        assert ans["margin"]<=0
    return dict(exact_entry_comparisons=35,positive_and_indefinite_controls=2)
