"""Lower bound four-electron energies by a screened comparison and the spectral theorem.

Inputs and the final quadratic-form tests are exact or outward bounded. NumPy only
proposes rational trial coefficients in variational lower bounds for Gram inverses.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod, isqrt
from pathlib import Path
import json
import numpy as np

from continuum import hankel, sources
from core_channels import shell_channel, twice, CN
from coulomb import det_moments, angular_norm, norm, add, clean
from hydrogen_shell import orbitals
from spectators import four, pieces, tables
from verify import positive
from helium import terms, trial_lower
from gaussians import upper
from lithium_trial import general_trial

S1=orbitals(1)
S2=orbitals(2)
GRID=10**16
cache=lru_cache(None)

def parity(d): return sum(s[1] for s in d)%2
def sigma(d): return sum(F(1,2*s[0]**2) for s in d)
def sn(d): return prod(norm(s) for s in d)
def mat(n): return [[F(0) for _ in range(n)] for _ in range(n)]

@cache
def states(n,m,par):
    source=combinations(orbitals(n),2) if n==m else product(orbitals(n),orbitals(m))
    return tuple(S1+(i,j) for i,j in source if i[2]+j[2]==i[3]+j[3]==0 and (i[1]+j[1])%2==par)

@cache
def logarithm(p):
    """Enclose log(p) on a 90-decimal lattice using the positive atanh series."""
    def unit(x):
        y=(x-1)/(x+1)
        assert 0<=y<=F(1,3)
        v=2*sum((y**(2*k+1)/(2*k+1) for k in range(105)),F(0))
        err=2*y**211/(211*(1-y*y))
        return v,v+err
    k=p.bit_length()-1
    s=10**90
    a,b=unit(F(p,2**k))
    if k:
        if p==2:
            a,b=unit(F(2))
        else:
            l,u=logarithm(2)
            a+=k*l
            b+=k*u
    return F(a.numerator*s//a.denominator,s),F(-(-b.numerator*s//b.denominator),s)

def upper_scalar(x):
    v=x.get(1,F(0))
    for p,c in x.items():
        if p!=1:
            lo,hi=logarithm(p)
            v+=c*(hi if c>0 else lo)
    return v

def enclose(x):
    lo=-upper_scalar({k:-c for k,c in x.items()})
    hi=upper_scalar(x)
    value=round(GRID*(lo+hi)/2)
    assert F(value-1,GRID)<=lo<=hi<=F(value+1,GRID)
    return F(value,GRID)

def free_weights(C,a,e,t,r):
    def inv(s):
        d=C-a*s-e
        assert d>0,("outside projection reaches proposed energy",s)
        return 1/d
    def hole(i,j):
        if i==2: return F(0)
        if i+j<=1: return inv(F(2,3))
        q=4-i-j
        return inv(F(i,2)+F(j,8)+(F(1,2*(t+1)**2) if q==1 else F(q,18)))
    def coefficient(i,j):
        return sum((-1)**(i+j-k-l)*comb(i,k)*comb(j,l)*hole(k,l)
                   for k in range(i+1) for l in range(j+1))
    rest=inv(1+F(1,(r+1)**2))
    dw={n:inv(1+F(1,2*n*n)+F(1,2*(t+1)**2))-rest for n in range(2,r+1)}
    def generic(d):
        return rest+sum(dw.get(o[0],0) for o in d[2:])
    return inv,hole,coefficient,rest,dw,generic

def addouter(total, vec, weight):
    for i,x in enumerate(vec):
        if x:
            for j in range(i,len(vec)):
                if vec[j]:
                    total[i][j]+=weight*x*vec[j]

def from_hydrogenic_block(configs,t,r,par,delta):
    """Build exact block moments once for all charges using these parameters."""
    st=tuple(d for n,m in configs for d in states(n,m,par))
    dim=len(st)
    low=tuple(combinations(S1+S2,2))+tuple(combinations(S1+S2,3))+tuple(combinations(S1+S2,4))
    sig=[sigma(d) for d in st]
    k=mat(dim)
    parts={}
    def store(key,i,j,expr):
        col=parts.setdefault(key,{})
        dest=col.setdefault((i,j),{})
        add(dest,expr)
    for i,bra in enumerate(st):
        for j in range(i,dim):
            ket=st[j]
            w,ww,wv,v,vv=det_moments(bra,ket)
            kk=w-delta*v
            k[i][j]=k[j][i]=kk
            assert kk==twice(*bra[2:],*ket[2:],delta)*CN**2
            total=dict(ww)
            add(total,wv,-2*delta)
            add(total,{1:delta**2*vv})
            store('all',i,j,total)
            for n in range(2,r+1):
                store(('shell',n),i,j,shell_channel(bra,ket,delta,orbitals(n)))
    explicit=[]
    for src in low:
        c=sum(s[0]==1 for s in src)
        v=len(src)-c
        if len(src)==4:
            if sum(s[2] for s in src) or sum(s[3] for s in src) or parity(src)!=par: continue
            arr=[four(src,b,delta) for b in st]
            for i,x in enumerate(arr):
                if x:
                    for j in range(i,dim): store((c,v),i,j,{1:x*arr[j]/sn(src)})
            continue
        active=[i for i,d in enumerate(st) if any(tables(src,d))]
        for idx,i in enumerate(active):
            for j in active[idx:]:
                a,b,q=pieces(src,st[i],st[j])
                total=dict(a)
                add(total,b,delta)
                add(total,q,delta**2)
                store((c,v),i,j,total)
        if len(src)==3 and c<2:
            for n in range(3,t+1):
                for u in orbitals(n):
                    d=src+(u,)
                    if sum(s[2] for s in d) or sum(s[3] for s in d) or parity(d)!=par: continue
                    vec=[four(d,b,delta) for b in st]
                    if any(vec): explicit.append((d,vec,('hole',c,3-c)))
    for n in range(2,r+1):
        for m in range(n,t+1):
            if (n,m) in configs: continue
            for d in states(n,m,par):
                vec=[twice(*d[2:],*b[2:],delta)*CN**2 for b in st]
                if any(vec): explicit.append((d,vec,'val'))
    sources3=[s for s in combinations(S1+S2,3) if sum(x[0]==1 for x in s)<2]
    sources3.extend(S1+(u,) for n in range(2,r+1) for u in orbitals(n))
    virtual=[]
    for src in sources3:
        mm=-sum(x[2] for x in src)
        spin=-sum(x[3] for x in src)
        if abs(spin)!=1: continue
        for ell in range(abs(mm),4):
            if (parity(src)+ell)%2!=par: continue
            cols=[]
            for b in st:
                u,v=sources(t,ell,mm,spin,src,b)
                cols.append([x-delta*y for x,y in zip(u,v)])
            if any(any(v) for v in cols):
                virtual.append((src,ell,mm,cols))
    return st,k,parts,explicit,virtual

def inverse_trial(g,cols):
    """Choose Y, then return the EXACT lower form F^T Y+Y^T F-Y^T G Y."""
    n=len(g)
    h=np.array(g,dtype=float)
    diag=np.sqrt(np.maximum(h.diagonal(),1e-100))
    ids=np.where(h.diagonal()>1e-35)[0]
    h=h[np.ix_(ids,ids)]/np.outer(diag[ids],diag[ids])
    w,v=np.linalg.eigh(h)
    good=w>1e-10*max(w)
    assert np.any(good)
    x=(v[:,good]/w[good])@(v[:,good].T@(np.array(cols,dtype=float)[:,ids].T/diag[ids,None]))
    y=[[F(0)]*n for _ in cols]
    for idx,i in enumerate(ids):
        for b in range(len(cols)):
            y[b][i]=F(float(x[idx,b]/diag[i])).limit_denominator(2**32)
    rem=[[sum((g[i][j]*u for j,u in enumerate(row) if u),F(0)) for i in range(n)] for row in y]
    size=len(cols)
    result=mat(size)
    for i in range(size):
        for j in range(i,size):
            result[i][j]=sum(a*b+c*(d-f) for a,b,c,d,f in zip(cols[i],y[j],y[i],cols[j],rem[j]))
    return result

def check(z,tau,e4,t,r,blocks,pair_blocks,reference,lower_bound):
    a=z-reference
    q=a+tau
    C=lower_bound/tau
    e=e4/q
    inv,hole,coefficient,rest,dw,generic=free_weights(C,a,e,t,r)
    for par,(st,k,parts,explicit,virtual) in enumerate(blocks):
        dim=len(st)
        norm=[sn(d) for d in st]
        # Rescale each determinant by a positive rational for a well-scaled final rounding.
        scales=[F(max(1,isqrt(v.numerator*10**24//v.denominator)),10**12) for v in norm]
        expr=[[{} for _ in st] for _ in st]
        for key,items in parts.items():
            if key=='all': wt=hole(0,0)
            elif key[0]=='shell': wt=dw[key[1]]
            else:
                wt=coefficient(*key)+(rest if key==(2,0) else 0)
            for (i,j),v in items.items(): add(expr[i][j],v,wt)
        residual=mat(dim)
        for d,row,rule in explicit:
            wt=inv(sigma(d))-(generic(d) if rule=='val' else hole(*rule[1:]))
            addouter(residual,row,wt/sn(d))
        for n,d in enumerate(st):
            addouter(residual,k[n],-generic(d)/norm[n])
        for src,ell,mm,cols in virtual:
            den=C-a*(sigma(src)+F(1,2*(t+1)**2))-e
            assert den>0
            h0,h1=hankel(t,ell)
            g=[[angular_norm(ell,mm)*(a*x+den*y) for x,y in zip(u,v)] for u,v in zip(h0,h1)]
            gain=inverse_trial(g,cols)
            for i in range(dim):
                for j in range(i,dim):
                    residual[i][j]-=a*gain[i][j]/(den*sn(src))
        if pair_blocks:
            for src,cut,g0,g1,cols in pair_blocks[par]:
                den=C-a*(sigma(src)+F(1,(cut+1)**2))-e
                assert den>0
                g=[[a*x+den*y for x,y in zip(u,v)] for u,v in zip(g0,g1)]
                gain=inverse_trial(g,cols)
                for i in range(dim):
                    for j in range(i,dim):
                        residual[i][j]-=a*gain[i][j]/(2*den*sn(src))
        A=[row[:] for row in k]
        for i,d in enumerate(st): A[i][i]-=(tau*sigma(d)+C)*norm[i]
        positive(A)
        test=mat(dim)
        for h,d in enumerate(st):
            proj=max(e+a*sigma(d)-C,F(3,10000))
            addouter(test,A[h],1/(proj*norm[h]))
        for i in range(dim):
            for j in range(i,dim):
                ex={p:-a/(scales[i]*scales[j]) for p,a in expr[i][j].items()}
                add(ex,{1:(test[i][j]-A[i][j]-residual[i][j])/(scales[i]*scales[j])})
                test[i][j]=enclose(ex)-(F(dim,GRID) if i==j else 0)
        positive(test)

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference',type=int,choices=(1,2),default=2,
                        help='Nuclear charge of the reference ion. Default 2 uses the helium result.')
    parser.add_argument('charges',type=int,nargs='*')
    args=parser.parse_args()
    reference=args.reference
    if reference==1:
        from hydride import lower_bound as hydride_lower
        lower_bound=hydride_lower()
    else:
        lower_bound=-F(116149,40000)
    data=json.loads(Path(__file__).with_name('anchor.json').read_text())
    groups=data['groups'] if reference==2 else data['hydride_groups']
    available={z for group in groups for z in group['charges']}
    assert available==(set(range(4,14)) if reference==2 else set(range(6,14)))
    cases=set(args.charges) if args.charges else available
    if not cases<=available:
        parser.error('A requested charge has no witness for this reference.')
    for group in groups:
        listed=set(group['charges'])&cases
        if not listed: continue
        t,r=group['tail'],group['resolved']
        configs=tuple(tuple(x) for x in group['configs'])
        tau=F(group['tau'])
        assert len(configs)==len(set(configs)) and all(2<=n<=r and n<=m<=t for n,m in configs)
        for z in listed:
            a=z-reference
            C=lower_bound/tau
            e=F(data['cases'][str(z)]['e4'])/(a+tau)
            inv,hole,_,_,_,_=free_weights(C,a,e,t,r)
            for n in range(2,r+1):
                for m in range(n,t+1):
                    if (n,m) not in configs: inv(1+F(1,2*n*n)+F(1,2*m*m))
            for c in (0,1):
                for v in range(5-c): hole(c,v)
                for n in range(3,t+1): inv(F(c,2)+F(3-c,8)+F(1,2*n*n))
        blocks=[from_hydrogenic_block(configs,t,r,par,reference-tau) for par in (0,1)]
        pair_blocks=None
        if group.get('pair'):
            from double_virtual import pair_sources
            pair_blocks=[pair_sources(row[0],r,group['pair']) for row in blocks]
        for z in sorted(listed):
            case=data['cases'][str(z)]
            p={s:F(c,data['he_den']) for s,c in zip(terms(data['he_degree']),case['he'])}
            e2=-z*z+z*trial_lower(z,p)
            if 'gaussian' in case:
                e3=upper(z,case['gaussian'])
            else:
                trial=case['trial']
                coeff={(F(trial['b']),j):F(z)**j*c for j,c in enumerate(trial['coefficients'])}
                e3=general_trial(z,F(trial['a']),coeff)
            e4=F(case['e4'])
            check(z,tau,e4,t,r,blocks,pair_blocks,reference,lower_bound)
            margin=e2+e4-2*e3
            assert margin>0
            print(f'Z={z}  E4 >= {e4}  D3 > {int(margin*10**6)}/10^6 hartree',flush=True)

if __name__=='__main__':
    main()
