"""Independent integer PSD test for mixed cells with up to three-dimer interactions.

SU(2) reduces positivity to central magnetization. Integer, unnormalized dimer
vectors give an exact congruence; rounded floating Cholesky factors are only
proposals. Every Gram product and acceptance margin below is exact.
"""
import argparse,json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import lcm,isqrt
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky
from scipy.linalg.lapack import dpotrf
from scipy.sparse.csgraph import connected_components,reverse_cuthill_mckee
from certificate import make,quantize,local_atoms,add
from mixed_cells import endpoints


def seed(record,g):
    weights=quantize(record,g)
    atoms=local_atoms(record['points'],record['extra'],record['operators'])
    result={}
    for w,a in zip(weights,atoms):
        for word,coeff in a.items():
            add(result,word,w*coeff)
    return result


def exact_matrix(record,g,include_states=False):
    groups=[endpoints(p) for p in record['points']]+[(tuple(p),) for p in record['extra']]
    owner={s:i for i,p in enumerate(groups) for s in p}
    dim=[2**len(p) for p in groups]
    offs=np.cumsum([0]+list(map(len,groups)))[:-1]
    n=sum(map(len,groups))
    state=np.arange(2**n,dtype=np.int32)
    mag=np.zeros(len(state),dtype=np.int8)
    zeros=np.zeros_like(mag)
    full=len(record['points'])
    for i,p in enumerate(groups):
        c=(state>>offs[i])&(dim[i]-1)
        if len(p)==2:
            mag+=np.array([0,2,0,-2],dtype=np.int8)[c]
            zeros+=np.isin(c,(0,2))
        else:
            mag+=1-2*c
    keep=(mag==n%2)&((state&((1<<(2*full))-1))!=0)
    state,zeros=state[keep],zeros[keep]
    index=np.full(2**n,-1,dtype=np.int32)
    index[state]=np.arange(len(state))
    poly=seed(record,g)
    divisor=lcm(*(x.denominator for x in poly.values()))
    multiples={k:int(v*divisor) for k,v in poly.items()}
    # At most three groups contribute squared column norms of two. Their
    # local congruence costs at most a factor eight, with a further factor
    # of at most sixteen from the common scale and the untouched groups.
    assert sum(abs(x) for x in multiples.values())*128 < 2**60
    terms=defaultdict(list)
    for word,v in multiples.items():
        which=tuple(sorted({owner[t[:3]] for t in word}))
        assert len(which)<=3
        terms[which].append((word,v))
    scale_bits=max(2,max(sum(dim[i]==4 for i in which) for which in terms))
    full_basis=np.array([[0,1,0,0],[1,0,1,0],[-1,0,1,0],[0,0,0,1]],dtype=np.int64)
    rows,cols,data=[],[],[]
    for which,words in terms.items():
        sites=[s for i in which for s in groups[i]]
        d=2**len(sites)
        m=np.zeros((d,d),dtype=np.int64)
        xbits=np.arange(d,dtype=np.int64)
        for word,v in words:
            flips=0; zmask=0; yc=0
            for t in word:
                bit=1<<(len(sites)-1-sites.index(t[:3]))
                if t[3] in ('X','Y'):
                    flips|=bit
                if t[3] in ('Z','Y'):
                    zmask|=bit
                yc+=int(t[3]=='Y')
            assert yc%2==0
            sig=np.array([(-1 if (int(x)&zmask).bit_count()%2 else 1) for x in xbits],dtype=np.int64)
            m[xbits^flips,xbits]+=v*sig*((-1)**(yc//2))
        transform=np.array([[1]],dtype=np.int64)
        for i in which:
            transform=np.kron(transform,full_basis if dim[i]==4 else np.eye(2,dtype=np.int64))
        core=transform.T@m@transform
        local=list(product(*(range(dim[i]) for i in which)))
        zcount=[sum(dim[i]==4 and c in (0,2) for i,c in zip(which,code)) for code in local]
        codes=np.zeros(len(state),dtype=np.int32)
        for i in which:
            codes=codes*dim[i]+((state>>offs[i])&(dim[i]-1))
        for old in range(d):
            ids=np.flatnonzero(codes==old)
            rest=zeros[ids]-zcount[old]
            for new in np.flatnonzero(core[:,old]):
                change=sum((b-a)<<int(offs[i]) for i,a,b in zip(which,local[old],local[new]))
                dest=index[state[ids]+change]
                exponent=scale_bits+rest-(rest+zcount[old])//2-(rest+zcount[new])//2
                assert exponent.min(initial=scale_bits)>=0 and exponent.max(initial=scale_bits)<=scale_bits+1
                valid=dest>=0
                # Removing the vacuum rows/columns computes a compression. Its
                # coupling vanishes separately because every primitive contains T or Q.
                rows.append(dest[valid]);cols.append(ids[valid])
                data.append(int(core[new,old])*(1<<exponent[valid].astype(np.int64)))
    out=sparse.coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),
                            shape=(len(state),len(state)),dtype=np.int64).tocsr()
    out.eliminate_zeros()
    assert (out-out.T).nnz==0
    den=(1<<scale_bits)*divisor
    return (out,den,state) if include_states else (out,den)


def spin_flip_blocks(matrix,state,record):
    """Split zero magnetization by the exact signed global spin flip."""
    full_count=len(record['points'])
    spins=2*full_count+len(record['extra'])
    assert spins%2==0
    flipped=state.copy()
    signs=np.ones(len(state),dtype=np.int64)
    for i in range(full_count):
        code=(state>>(2*i))&3
        flipped^=((code&1)<<(2*i+1))
        signs[code==0]*=-1
    flipped^=((1<<len(record['extra']))-1)<<(2*full_count)
    perm=np.searchsorted(state,flipped)
    assert np.array_equal(state[perm],flipped)
    indices=np.arange(len(state))
    assert np.array_equal(perm[perm],indices) and np.all(signs*signs[perm]==1)
    signed=matrix.multiply(signs[:,None]).multiply(signs[None,:]).tocsr()
    assert (signed-matrix[perm,:][:,perm]).nnz==0
    assert int(abs(matrix.data).max())*4<2**62
    pairs=indices[indices<perm]
    fixed=indices[indices==perm]
    sectors=[]
    for parity in (1,-1):
        reps=np.r_[pairs,fixed[signs[fixed]==parity]]
        rows=np.r_[reps,perm[pairs]]
        cols=np.r_[np.arange(len(reps)),np.arange(len(pairs))]
        vals=np.r_[np.ones(len(reps),dtype=np.int64),parity*signs[pairs]]
        basis=sparse.csr_matrix((vals,(rows,cols)),shape=(len(state),len(reps)))
        block=(basis.T@(matrix@basis)).tocsr()
        block.eliminate_zeros()
        assert (block-block.T).nnz==0
        sectors.append(block)
    assert sum(a.shape[0] for a in sectors)==len(state)
    return sectors


def row_margins(block,diag):
    n=block.shape[1]
    if int(np.abs(block).max(initial=0))*(n+2)<2**63:
        return 2*diag-np.abs(block).sum(axis=1)
    return np.array([2*int(q)-sum(abs(int(x)) for x in row) for q,row in zip(diag,block)],dtype=object)


def blocked_gram(mat,power,shift):
    """Keep one dense factor at a time; certify lower rectangular tiles exactly."""
    n=mat.shape[0]
    norm=1<<power
    coo=mat.tocoo()
    raw=np.zeros((n,n),dtype=float,order='F')
    raw[coo.row,coo.col]=coo.data.astype(float)/norm
    raw.flat[::n+1]-=shift
    factor,info=dpotrf(raw,lower=1,clean=0,overwrite_a=1)
    del raw,coo
    if info:
        return None
    high=np.empty((n,n),dtype=np.int16)
    low=np.empty_like(high)
    largest=0
    for s in range(0,n,96):
        end=min(s+96,n)
        vals=np.rint(factor[s:end]*(1<<31)).astype(np.int64)
        vals[np.arange(n)[None,:]>np.arange(s,end)[:,None]]=0
        hi=(vals+(1<<14))>>15
        lo=vals-(hi<<15)
        assert int(abs(hi).max())<=32767 and int(abs(lo).max())<=32767
        high[s:end]=hi;low[s:end]=lo
        hn=int((hi*hi).sum(axis=1).max())
        ln=int((lo*lo).sum(axis=1).max())
        largest=max(largest,((isqrt(hn)+1)*(1<<15)+isqrt(ln)+1)**2)
    del factor
    assert largest+(int(abs(mat.data).max())<<(62-power))<2**63
    assert n*65536**2<2**53
    # Three integer dot products. Each BLAS result is exact because all
    # sums of absolute scalar products lie below the 53-bit integer ceiling.
    sums=np.zeros(n,dtype=np.int64)
    diagonals=np.zeros(n,dtype=np.int64)
    span=384
    for j in range(0,n,span):
        je=min(n,j+span)
        hj=high[j:je,:je].astype(float);lj=low[j:je,:je].astype(float);pj=hj+lj
        for i in range(j,n,span):
            ie=min(n,i+span)
            hi=high[i:ie,:je].astype(float);li=low[i:ie,:je].astype(float)
            hh=(hi@hj.T).astype(np.int64);ll=(li@lj.T).astype(np.int64)
            mixed=((hi+li)@pj.T).astype(np.int64)-hh-ll
            gram=(hh<<30)+(mixed<<15)+ll
            residual=(mat[i:ie,j:je].toarray()<<(62-power))-gram
            absolute=np.abs(residual)
            if int(absolute.max(initial=0))*n>2**62:
                return None
            sums[i:ie]+=absolute.sum(axis=1)
            if i!=j:
                sums[j:je]+=absolute.sum(axis=0)
            else:
                diagonals[i:ie]=residual.diagonal()
    margin=int((2*diagonals-sums).min())
    if margin>=0:
        return dict(n=n,method='tiled_integer_gram',margin=margin,scale_power=power)
    return None


def gram_check(mat):
    n=mat.shape[0]
    diag=mat.diagonal()
    assert int(abs(mat.data).max(initial=0))*(int(np.diff(mat.indptr).max(initial=0))+2)<2**62
    simple=2*diag-np.asarray(abs(mat).sum(axis=1)).reshape(-1)
    if simple.min()>=0:
        return dict(n=n,method='diagonal',margin=int(simple.min()))
    ordering=reverse_cuthill_mckee(mat,symmetric_mode=True)
    mat=mat[ordering,:][:,ordering]
    power=int(np.abs(mat.data).max()).bit_length()+2
    assert power<62
    if n>=6000:
        for shift in (1/131072,1/524288,1/2097152,1/8388608):
            result=blocked_gram(mat,power,shift)
            if result is not None:
                return result
        raise ArithmeticError(f'No exact tiled Gram certificate for order {n}')
    mat=mat.toarray()
    square_shift=62-power
    norm=mat.astype(float)/(1<<power)
    maxshift=1/65536
    for shift in (maxshift,maxshift/4,maxshift/16,maxshift/64):
        a=norm.copy(order='F')
        a.flat[::n+1]-=shift
        try:
            proposal=cholesky(a,lower=True,overwrite_a=True,check_finite=False)
        except np.linalg.LinAlgError:
            continue
        l=np.rint((1<<31)*np.tril(proposal)).astype(np.int64)
        high=(l+(1<<14))>>15
        low=l-(high<<15)
        maxhi=int(abs(high).max());maxlo=int(abs(low).max())
        assert n*max(maxhi,maxlo)**2<2**53
        hnorm=int((high*high).sum(axis=1).max())
        lnorm=int((low*low).sum(axis=1).max())
        bound=((isqrt(hnorm)+1)*(1<<15)+isqrt(lnorm)+1)**2
        assert bound+(int(abs(mat).max())<<square_shift)<2**63
        high,low=high.astype(float),low.astype(float)
        margin=None
        for s in range(0,n,96):
            end=min(n,s+96)
            gram=(high[s:end]@high.T).astype(np.int64)<<30
            cross=(high[s:end]@low.T).astype(np.int64)+(low[s:end]@high.T).astype(np.int64)
            gram+=cross<<15
            gram+=(low[s:end]@low.T).astype(np.int64)
            diff=(mat[s:end,:]<<square_shift)-gram
            diag=diff[np.arange(end-s),np.arange(s,end)]
            least=int(row_margins(diff,diag).min())
            margin=least if margin is None else min(margin,least)
            if margin<0:
                break
        if margin>=0:
            return dict(n=n,method='integer_gram',margin=margin,scale_power=power)
    raise ArithmeticError(f'No exact PSD certificate for block order {n}')


def check_periodic_support(cert):
    """Check every possible identification of sites for even sides of at least four."""
    max_span=[0,0,0]
    for term in cert['terms']:
        sites={tuple(site[:3]) for _,word in term['matrix'] for site in word}
        span=[max(coords)-min(coords) for coords in zip(*sites)]
        # All periods greater than the span distinguish exactly the same pairs.
        periods=[range(4,max(6,2*(s//2+1)+1),2) for s in span]
        for box in product(*periods):
            wrapped={tuple(x%p for x,p in zip(site,box)) for site in sites}
            if len(wrapped)!=len(sites):
                raise ValueError(f'Local spins coincide on a periodic box of size {box}')
        max_span=list(map(max,zip(max_span,span)))
    return dict(minimum_even_sides=[4,4,4],maximum_coordinate_differences=max_span)


def verify(record,g):
    # make() also expands all translated words and checks exact equality to
    # every physical intradimer, planar and interlayer coupling.
    cert=make(record,g)
    periodic=check_periodic_support(cert)
    m,den,state=exact_matrix(record,g,include_states=True)
    physical=2*len(record['points'])+len(record['extra'])
    sectors=spin_flip_blocks(m,state,record) if physical>=20 and physical%2==0 else [m]
    blocks=[]
    for sector in sectors:
        num,labels=connected_components(sector,directed=False)
        for k in range(num):
            inds=np.flatnonzero(labels==k)
            blocks.append(gram_check(sector[inds,:][:,inds]))
    return dict(g=str(g),h='9/100',denominator=den,central_dimension=m.shape[0],
                translated_terms=len(cert['terms']),periodic_support=periodic,
                spin_flip_sector_sizes=[a.shape[0] for a in sectors] if len(sectors)>1 else [],
                blocks=blocks)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    p=argparse.ArgumentParser()
    p.add_argument('record',type=Path);p.add_argument('g',type=F);p.add_argument('output',type=Path)
    a=p.parse_args()
    data=verify(json.loads(a.record.read_text()),a.g)
    a.output.write_text(json.dumps(data,indent=2)+'\n')
    print(data['g'],data['central_dimension'],len(data['blocks']),max(b['n'] for b in data['blocks']),'exact PSD')
