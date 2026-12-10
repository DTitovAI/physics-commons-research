"""Exact rank tests for the stable AKLT tower quotient and finite ferromagnets.

Dependencies: numpy and python-flint. All constraints have integer entries.
The two pieces of a complex Hermitian density are handled over the reals.
"""
from functools import lru_cache
from itertools import product
from math import gcd, lcm
from argparse import ArgumentParser
import json
import numpy as np
from flint import fmpz_mat, fmpq_mat

DT = np.int64
TENSORS = np.array([[[0,2],[0,0]],[[-1,0],[0,1]],[[0,0],[-1,0]]],dtype=DT)


def words(d,length):
    return list(product(range(d),repeat=length))


def product_tensor(word):
    a = np.eye(2,dtype=DT)
    for letter in word:
        a = a @ TENSORS[letter]
    return a


def strip_identity(word):
    first = next((i for i,x in enumerate(word) if x),len(word))
    last = next((i for i in range(len(word)-1,-1,-1) if word[i]),first-1)
    return tuple(word[first:last+1])


def orbit_sums(rows, labels):
    keys = list(map(strip_identity,labels))
    lookup = {key:i for i,key in enumerate(sorted(set(keys)))}
    result = np.zeros((len(lookup),rows.shape[1]), dtype=DT)
    np.add.at(result,[lookup[k] for k in keys],rows)
    return result


def embedding_gram_input(d,r):
    """Coefficients of the translate sum in a product operator basis starting with I."""
    basis = words(d,r)
    cols = []
    diagonal = [((j,j),-1) for j in range(1,d)]
    for u in basis:
        for v in basis:
            choices = [[(0,1)]+diagonal if (a,b)==(0,0) else [((a,b),1)] for a,b in zip(u,v)]
            col = {}
            for term in product(*choices):
                # 0 means identity only. All other labels are ordered pairs.
                key = strip_identity([v for v,_ in term])
                value = (-1)**sum(k<0 for _,k in term)
                col[key] = col.get(key,0)+value
            cols.append(col)
    keys = {k:i for i,k in enumerate(set().union(*cols))}
    mat = np.zeros((len(keys),len(cols)),dtype=DT)
    for i,col in enumerate(cols):
        for k,v in col.items():
            mat[keys[k],i] = v
    return mat


@lru_cache(None)
def lifting():
    """Integer multiple of the left inverse which turns two sites into a virtual bond."""
    t = np.array([product_tensor(w).reshape(-1) for w in words(3,2)])
    square = t
    for unit in np.eye(9,dtype=DT).T:
        amended = np.column_stack([square,unit])
        if fmpz_mat(amended.tolist()).rank() == amended.shape[1]:
            square = amended
    inv = fmpq_mat(square.tolist()).inv()
    denom = lcm(*(int(x.denominator) for x in inv.entries()))
    rows = [int(x*denom) for x in inv.entries()]
    order = [0,3,6,9]+[p for p in range(12) if p%3!=0][:5]
    j = np.zeros((12,9),dtype=DT)
    j[order,:] = np.array(rows,dtype=DT).reshape(9,9)
    assert np.array_equal((j@t)[[0,3,6,9]],denom*np.eye(4,dtype=DT))
    assert np.all((j@t)[[i for i in range(12) if i%3!=0]]==0)
    return j


def output_action(r,offset):
    b = r//2+1
    q = 3**r
    seq = words(3,2*b)
    raw = np.stack([product_tensor(w) for w in seq])
    pairs = np.arange(len(seq)).reshape([3]*(2*b))
    inside = list(range(offset,offset+r))
    outside = [j for j in range(2*b) if j not in inside]
    positions = pairs.transpose(inside+outside).reshape(q,-1)
    acted = np.zeros((len(seq),2,2,q*q),dtype=DT)
    for u,v in product(range(q),repeat=2):
        acted[positions[u],:,:,q*u+v] = raw[positions[v]]
    local_map = lifting()
    for _ in range(b-1):
        local_map = np.kron(local_map,lifting())
    lifted = (local_map@acted.reshape(len(seq),-1)).reshape(12**b,2,2,q*q)
    cells = np.zeros((12**(b+1),q*q),dtype=DT)
    for k,x in enumerate(words(12,b)):
        left = [v//6 for v in x]; right = [(v//3)%2 for v in x]; flag = [v%3 for v in x]
        for outer_left,outer_right in product(range(2),repeat=2):
            labels = [2*outer_left+left[0]]
            labels += [4*flag[i]+2*right[i]+left[i+1] for i in range(b-1)]
            labels += [4*flag[-1]+2*right[-1]+outer_right]
            ix = 0
            for digit in labels:
                ix = 12*ix+digit
            cells[ix] = lifted[k,outer_left,outer_right]
    cells = cells.reshape([12]*(b+1)+[q*q])
    for axis in range(b+1):
        view = cells.swapaxes(0,axis)
        view[3] -= view[0]  # send the reference (00+11, flag 0) to letter 0
    return cells.reshape(-1,q*q)


def conjugation_coeffs(x,r,offset):
    """Map an impurity on the undeformed reference to h acting on every raised state."""
    q = 3**r
    degree = [x.reshape([x.shape[0]]+[3]*(2*r))]
    for k in range(2*r):
        # U^-1 on ket (minus -> plus), U on covector (plus -> minus).
        src,dest,sgn = (0,2,-1) if k<r else (2,0,1)
        sgn *= (-1)**((k%r)+offset)
        degree.append(np.zeros_like(degree[0]))
        for j in range(len(degree)-1,0,-1):
            dst = degree[j].swapaxes(1,k+1)
            old = degree[j-1].swapaxes(1,k+1)
            dst[:,dest] += sgn*old[:,src]
    return [m.reshape(-1,q*q) for m in degree]


def split(x,q):
    y = x.reshape(-1,q,q)
    i,j = np.triu_indices(q)
    sym = y[:,i,j]+y[:,j,i]*(i!=j)
    i,j = np.triu_indices(q,1)
    skew = y[:,i,j]-y[:,j,i]
    return [sym,skew]


def gram(x):
    if not len(x):
        return np.zeros((x.shape[1],x.shape[1]),dtype=DT)
    # Signed int64 dot products are exact under this absolute partial-sum bound.
    assert len(x)*int(np.max(np.abs(x)))**2 < 2**56
    return np.einsum('ki,kj->ij',x,x,dtype=DT,optimize=False)


def gram_parts(mats,q):
    totals = [None,None]
    max_accum = 0
    for x in mats:
        pieces = split(x,q)
        max_accum += max(len(t)*int(np.max(np.abs(t),initial=0))**2 for t in pieces)
        assert max_accum < 2**61
        for i,piece in enumerate(pieces):
            g = gram(piece[np.any(piece,axis=1)])
            totals[i] = g if totals[i] is None else totals[i]+g
    return [fmpz_mat(m.tolist()) for m in totals]


def quotient(global_action,local_action,embedding):
    rows = []
    for g,l,e in zip(global_action,local_action,embedding):
        ranks = [v.rank() for v in (g,l,e,l+e)]
        rows.append({'global':ranks[0], 'local':ranks[1],'embedding':ranks[2],
                     'joint_local_embedding':ranks[3],
                     'quotient':ranks[1]+ranks[2]-ranks[0]-ranks[3]})
    return {'parts':rows,'dimension':sum(v['quotient'] for v in rows)}


def aklt_matrices(r):
    q = 3**r
    a,b = (output_action(r,j) for j in (0,1))
    # Retain only nonzero rows, with the same row map on both terms before adding.
    labels = words(12,r//2+2)
    combined = [orbit_sums(m,labels) for m in (a,b)]
    active = np.any(combined[0],axis=1)|np.any(combined[1],axis=1)
    ca,cb = (conjugation_coeffs(m[active],r,j) for j,m in enumerate(combined))
    g = gram_parts([x+y for x,y in zip(ca,cb)],q)
    local = []
    for j,m in enumerate((a,b)):
        local.extend(conjugation_coeffs(m[np.any(m,axis=1)],r,j))
    l = gram_parts(local,q)
    e = gram_parts([embedding_gram_input(3,r)],q)
    return g,l,e


def aklt(r):
    return quotient(*aklt_matrices(r))


def primitive_kernel(matrix):
    basis,n = matrix.nullspace()
    columns = []
    for j in range(n):
        v = [int(basis[i,j]) for i in range(basis.nrows())]
        divisor = gcd(*v)
        if next(k for k in v if k)<0:
            divisor = -divisor
        columns.append(tuple(k//divisor for k in v))
    return sorted(columns,key=lambda v:(sum(k!=0 for k in v),max(map(abs,v)),v))


def representatives(r):
    q = 3**r
    answer = []
    for part,(g,l,e) in enumerate(zip(*aklt_matrices(r))):
        known = primitive_kernel(l)+primitive_kernel(e)
        candidates = primitive_kernel(g)
        columns = known+candidates
        if not columns:
            continue
        joined = fmpq_mat([list(x) for x in zip(*columns)])
        rref,rank = joined.rref()
        pivots = [next(j for j in range(rref.ncols()) if rref[i,j]) for i in range(rank)]
        basis_labels = list(zip(*np.triu_indices(q,part)))
        for j in pivots:
            if j<len(known):
                continue
            vector = columns[j]
            assert not any((g*fmpz_mat([[a] for a in vector])).entries())
            entries = [[int(u),int(v),c] for (u,v),c in zip(basis_labels,vector) if c]
            answer.append({'type':('real symmetric','imaginary antisymmetric')[part],'entries':entries})
    return answer


def direct_ring(density_range,length,model):
    d = 3 if model=='AKLT' else 2
    q = d**density_range
    seq = words(d,length)
    ix = np.arange(len(seq)).reshape([d]*length)
    if model=='AKLT':
        state = np.array([np.trace(product_tensor(x)) for x in seq],dtype=DT)
        tower = [state]
        for k in range(1,length//2+1):
            raised = np.zeros_like(ix)
            for site in range(length):
                target = raised.swapaxes(0,site)
                target[0] += (-1)**site * state.reshape(ix.shape).swapaxes(0,site)[2]
            assert np.all(raised%k==0)
            state = raised.reshape(-1)//k
            if np.any(state):
                tower.append(state)
    else:
        weights = np.array([sum(x) for x in seq])
        tower = [(weights==k).astype(DT) for k in range(length+1)]
    loc,all_terms = [],[]
    for psi in tower:
        total = np.zeros((len(seq),q*q),dtype=DT)
        for site in range(length):
            sites = [(site+j)%length for j in range(density_range)]
            outside = [j for j in range(length) if j not in sites]
            view = ix.transpose(sites+outside).reshape(q,-1)
            sub = np.zeros_like(total)
            for u,v in product(range(q),repeat=2):
                sub[view[u],u*q+v] = psi[view[v]]
            total += sub
            if site==0:
                loc.append(sub)
        all_terms.append(total)
    assert length>=2*density_range+1
    return quotient(gram_parts(all_terms,q),gram_parts(loc,q),gram_parts([embedding_gram_input(d,density_range)],q))


if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--aklt-only',type=int)
    parser.add_argument('--representatives',action='store_true')
    args=parser.parse_args()
    if args.representatives:
        print(json.dumps({str(r):representatives(r) for r in (1,2,3)},indent=2))
    elif args.aklt_only:
        print(json.dumps(aklt(args.aklt_only),indent=2))
    else:
        stable={str(r):aklt(r) for r in (1,2,3)}
        finite_aklt={str((r,n)):direct_ring(r,n,'AKLT') for r,n in ((1,4),(1,6),(2,6),(2,8),(3,8))}
        finite_ferro={str(r):direct_ring(r,2*r+1,'ferromagnet') for r in (1,2,3,4)}
        assert all(v['dimension']==int(r)**2-1 for r,v in finite_ferro.items())
        for (r,n) in ((1,4),(1,6),(2,6),(2,8),(3,8)):
            assert finite_aklt[str((r,n))]==stable[str(r)]
        assert [stable[str(r)]['dimension'] for r in (1,2,3)]==[0,1,4]
        print(json.dumps({'stable_AKLT':stable,'direct_AKLT':finite_aklt,'direct_ferromagnet':finite_ferro},indent=2))
