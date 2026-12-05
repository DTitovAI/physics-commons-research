"""All two-site Clifford deformations of Golay, with every syndrome and output origin."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from golay import N, M, basis, span, weights, fourier, ternary_digits


def split_planes():
    points = np.array(list(product(range(3),repeat=4)), dtype=np.int16)
    form = np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]])
    def label(vec): return vec @ [27,9,3,1]
    splits = set()
    for x,y in combinations(points[1:],2):
        if x @ form @ y % 3 == 0: continue
        plane = [a*x+b*y for a,b in product(range(3), repeat=2)]
        perp = points[((points@form@x)%3==0) & ((points@form@y)%3==0)]
        cover = set(label(np.array(plane)%3)) | set(label(perp))
        cover.remove(0)
        assert len(cover)==16
        splits.add(tuple(sorted(int(i) for i in cover)))
    assert len(splits)==45
    return sorted(splits)


def check_pair_orbit(rows):
    classical = rows[:5,:N]
    words = {tuple(v) for v in span(classical)}
    orbit=set()
    for a in {i*i%N for i in range(1,N)}:
        for b in range(N):
            perm=(a*np.arange(N)+b)%N
            assert all(tuple(r[perm]) in words for r in classical)
            orbit.add(tuple(sorted([int(perm[0]),int(perm[1])])))
    assert len(orbit)==55


def record_coefficients():
    """Each integer approximates 10^10 times the algebraic summand with error <1."""
    def cubic(x): return 15*x**3-31*x**2+33*x-9
    lo,hi=Q(38715434647179,10**14),Q(38715434647180,10**14)
    if not cubic(lo)<0<cubic(hi):
        lo,hi=Q(38,100),Q(39,100)
        for _ in range(70):
            mid=(lo+hi)/2
            if cubic(mid)<0:lo=mid
            else:hi=mid
    scale=10**10
    output=[]
    for multiplier in (False,True):
        co=[]
        for w in range(N+1):
            left,right=sorted([((lo-1)/2)**w, ((hi-1)/2)**w]); factors=(4*(1-hi),4*(1-lo)) if multiplier else (1,1)
            bounds=[scale*k*f for k in (left,right) for f in factors]
            value=round((min(bounds)+max(bounds))/2)
            assert all(abs(b-value)<1 for b in bounds)
            co.append(value)
        output.append(np.array(co,dtype=np.int64))
    return output


def run():
    rows=basis(); check_pair_orbit(rows)
    words=span(rows); wt=weights(words)
    pair=words[:,[0,N,1,N+1]].astype(np.int16) @ [27,9,3,1]
    old=(words[:,0] | words[:,N]).astype(bool).astype(np.int8) + (words[:,1] | words[:,N+1]).astype(bool).astype(np.int8)
    external=wt-old
    powers=np.array([(-3)**j*10**(N-j) for j in range(N+1)],dtype=np.int64)
    record=record_coefficients()
    output=[]
    for one in split_planes():
        local=np.full(81,2,dtype=np.int8);local[0]=0;local[list(one)]=1
        w=external+local[pair]
        v=powers[w]; z=fourier(v,12).reshape(M,9); d=z.sum(axis=1)//9
        assert np.all(d>0)
        gap=5*z+7*d[:,None]  # positive exactly when f(2/5)>2/5
        assert np.min(gap)>0
        best=int(np.argmin(z/d[:,None])); den=int(d[best//9]); num=int(z.flat[best]); ratio=Q(3*den+num,4*den)
        # Prove the reported minimum in integers using Python's unbounded arithmetic.
        zbound=z.astype(object)*den-d.astype(object)[:,None]*num
        assert np.min(zbound)==0
        scaled=record[0][w].copy(); scaled[::9]=record[1][w[::9]]
        at_record=fourier(scaled,12); unsure=np.flatnonzero(at_record<=len(w))
        assert np.min(at_record)>=-len(w)  # strict negatives would require further investigation
        # In this family, all values too small for interval certification must be
        # the standard zero branch, with its identical unsigned weight enumerator.
        ambiguous=[]
        for k in unsure:
            assert k==0 and np.array_equal(np.bincount(w[::9],minlength=12),[1,0,0,0,0,0,528,0,7920,11000,23760,15840])
            ambiguous.append(int(k))
        output.append({'one_site_labels':list(one), 'minimum_at_two_fifths':str(ratio),
                       'best_character':ternary_digits(best,12), 'minimum_integer_gap':int(gap.min()),
                       'record_equalities':ambiguous})
    return output

if __name__=='__main__':
    results=run()
    Path(__file__).with_name('two-site.json').write_text(json.dumps(results, indent=1)+'\n')
    print('45 symplectic splittings x 55 pairs x 531441 syndrome/frame choices covered.')
    print('Best target output',min(Q(x['minimum_at_two_fifths']) for x in results))
    print('Number of splittings matching the old threshold:',sum(bool(x['record_equalities']) for x in results))
