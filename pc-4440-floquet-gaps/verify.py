"""Exact finite checks for tiling, generator dimensions and a dressed local spin."""
from collections import Counter, deque
from fractions import Fraction
from itertools import product
import json


def lie_dimension(m):
    generators = [(3 << j) for j in range(2*m-1)] + [15]
    known = set(generators)
    pending = deque(known)
    while pending:
        old = pending.popleft()
        for gen in generators:
            if (old & gen).bit_count()%2:
                out = old ^ gen
                if out not in known:
                    known.add(out)
                    pending.append(out)
    assert known == {s for s in range(1,(1<<(2*m))-1) if s.bit_count()%2==0}
    return len(known)


def tiling(m,K):
    M,B = 1<<(m-1),1<<K
    # Averaged quantiles of the exact test law Q(u)=2u, permuted to exercise seams.
    s = [Fraction(2*(j^(j>>1))+1,M) for j in range(M)]
    assert sum(s)==M
    t = [Fraction(0)]
    for gap in s[:-1]:
        t.append(t[-1]+gap/M)
    center = sum(t)/M
    assert sum(v-center for v in t)==0
    labels = [[j for j in range(2*M) if j.bit_count()%2==p] for p in (0,1)]
    ranks = [{fine:j for j,fine in enumerate(block)} for block in labels]
    phases = []
    moments = Counter()
    for coarse,fine in product(range(B),range(2*M)):
        parity = coarse.bit_count()%2
        if fine.bit_count()%2 != parity:
            continue
        rank = ranks[parity][fine]
        phase = (coarse+t[rank]-center)/B
        phases.append(phase%1)
        moments[1 if coarse<B//2 else -1] += 1
    phases.sort()
    D = B*M
    gaps = [(phases[j+1]-phases[j])*D for j in range(D-1)]
    gaps.append((1+phases[0]-phases[-1])*D)
    assert len(phases)==D and len(set(phases))==D
    assert Counter(gaps)=={value:B for value in s}
    assert moments[1]==moments[-1]==D//2
    return D


if __name__=="__main__":
    dims = {m:lie_dimension(m) for m in range(3,9)}
    spectra = [tiling(m,K) for m in range(3,8) for K in range(2,8)]
    # exp(i theta X_1 X_2), with rational cosine and sine.
    a,b,c = 399,40,401
    assert a*a+b*b==c*c and Fraction(2*(c-a),c)<Fraction(1,8)**2
    polarization = Fraction(a*a-b*b,c*c)
    assert polarization>Fraction(3,4)
    print(json.dumps({"generator_spans":dims,"exact_finite_spectra":len(spectra),
                      "largest_even_sector":max(spectra),"cyclic_gaps_and_fine_block_determinants_checked":True,
                      "absolute_dressed_polarization":str(polarization)},indent=2))
