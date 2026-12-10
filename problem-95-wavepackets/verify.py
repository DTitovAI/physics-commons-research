"""Exact independent Fock-space controls for the three-photon readout theorem."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod
import json
from crosscheck import crosscheck

def cyclic_output(tags):
    """Dual-rail cyclic router followed by three balanced beamsplitters.

    Raw real integer packet vectors are normalized at the end. The hidden mode is
    kept explicitly through all interference and traced only after squaring.
    """
    laws = {}
    for tail in product((0,1),repeat=2):
        word = (0,*tail)
        for sign in (1,-1):
            refined = Counter()
            for bits,coefficient in [(word,1), (tuple(1-t for t in word),sign)]:
                amp = {():coefficient}
                for q,bit in enumerate(bits):
                    arm = (q+bit)%3
                    nxt = Counter()
                    for occ,a in amp.items():
                        for output_bit in (0,1):
                            for label,w in enumerate(tags[q]):
                                if w:
                                    key = tuple(sorted((*occ,(2*arm+output_bit,label))))
                                    nxt[key] += a*w*(-1 if output_bit*bit else 1)
                    amp = nxt
                refined.update(amp)
            norm = 16 * prod(sum(w*w for w in v) for v in tags)
            coarse = Counter()
            for record,amplitude in refined.items():
                if amplitude:
                    multiplicity = prod(factorial(count) for count in Counter(record).values())
                    key = tuple(m for m,_ in record)
                    coarse[key] += F(amplitude**2*multiplicity, norm)
            assert sum(coarse.values()) == 1
            laws[(word,sign)]=coarse
    return laws

def summarize(laws):
    success = F(0)
    patterns = sorted(set().union(*laws.values()))
    maximum = F(0)
    for pattern in patterns:
        probs = [row[pattern] for row in laws.values()]
        confidence=max(probs)/sum(probs)
        maximum=max(maximum,confidence)
        if confidence == 1:
            success += sum(probs)/8
    return str(success), str(maximum)

def controls():
    single=(1,0,0); double=(1,1,0); triple=(2,-1,0)
    test = {
        "identical":(single,single,single),
        "one_mismatch_overlap_squared_9_10":(single,single,(3,1,0)),
        "pairwise_distinct_span_two":(single,double,triple),
        "pairwise_distinct_span_three":(single,double,(1,1,1)),
        "orthogonal":((1,0,0),(0,1,0),(0,0,1)),
    }
    results={name:summarize(cyclic_output(tags)) for name,tags in test.items()}
    assert results["identical"] == ("1/4","1")
    assert all(result[0]=="0" for key,result in results.items() if key!="identical")
    assert results["one_mismatch_overlap_squared_9_10"] == ("0","19/20")
    assert results["orthogonal"] == ("0","1/2")
    tagged=cyclic_output(test["one_mismatch_overlap_squared_9_10"])
    # Confidence bound includes every output record, even with collisions.
    s=F(9,10)
    for patt in combinations_with_replacement(range(6),3):
        probs=[row[patt] for row in tagged.values()]
        assert max(probs)*(2+s) <= (1+2*s)*sum(probs)
    mixture={key:Counter() for key in tagged}
    for tags in product((single,double),repeat=3):
        for key,law in cyclic_output(tags).items():
            for event,p in law.items():mixture[key][event] += p/8
    assert summarize(mixture)[0]=="0"
    # For each choice of two cuts, agreeing on either labelled photon gives a
    # connected six-cycle on the permutation terms. Relative signs alternate.
    perms=list(permutations(range(3)))
    for i,j in [(0,1),(0,2),(1,2)]:
        edges={p:{q for q in perms if p!=q and (p[i]==q[i] or p[j]==q[j])} for p in perms}
        assert all(len(v)==2 for v in edges.values())
        signs={perms[0]:1}; queue=[perms[0]]
        while queue:
            p=queue.pop()
            for q in edges[p]:
                if q not in signs:
                    signs[q]=-signs[p]; queue.append(q)
                assert signs[p]==-signs[q]
        assert len(signs)==6 and sum(signs.values())==0
    # Two mutually orthogonal output rows proportional to (++ ++ ++) and
    # (+- +- +-). For the (u,u,v) pattern the eight logical amplitudes
    # are proportional to the sum of the three local signs.
    amps={bits:sum((-1)**v for v in bits) for bits in product((0,1),repeat=3)}
    posterior=F((amps[(0,0,0)]-amps[(1,1,1)])**2,2*sum(v*v for v in amps.values()))
    assert posterior==F(3,4)
    return {"independent_dense_crosscheck":crosscheck(),
            "cyclic_analyzer_success_and_max_posterior": results,
            "mixed_independent_success":summarize(mixture)[0],
            "two_plus_one_collision_posterior":str(posterior),
            "one_mismatched_general_upper_at_9_10":str((1+2*s)/(2+s)),
            "connected_permutation_cycles_checked":3}

if __name__=="__main__":
    print(json.dumps(controls(),indent=2))
