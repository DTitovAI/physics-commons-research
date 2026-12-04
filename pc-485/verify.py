"""Exact finite-state checks for the two-level resistance-noise test. Python 3."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json


def telegraph(q, low, high):
    """q is the unit-lag relaxation factor; the two levels are already centered."""
    return F(q), (F(low), F(high)), (F(high, high-low), F(-low, high-low))


def moment_oracle(sources, gaussian_variance=0):
    """Enumerate the aggregate hidden chain; expand independent Gaussian moments by Wick."""
    states = tuple(product(*(range(len(x[1])) for x in sources)))
    weights = [product_of(s[2][i] for s,i in zip(sources,state)) for state in states]
    levels = [sum(s[1][i] for s,i in zip(sources,state)) for state in states]

    @lru_cache(None)
    def transition(gap):
        return [[product_of(s[0]**gap*(i==j)+(1-s[0]**gap)*s[2][j]
                            for s,i,j in zip(sources,a,b)) for b in states] for a in states]

    @lru_cache(None)
    def hidden(times):
        if not times:
            return F(1)
        values = [p*x for p,x in zip(weights,levels)]
        for a,b in zip(times,times[1:]):
            P = transition(b-a)
            values = [levels[j]*sum(v*row[j] for v,row in zip(values,P)) for j in range(len(states))]
        return sum(values)

    def gcov(t,s):
        # Colored background, which alternates sign at integer lags.
        return gaussian_variance*F(-2,3)**abs(t-s)

    def gaussian(times):
        if not times:
            return F(1)
        if len(times)%2:
            return F(0)
        return sum(gcov(times[0],times[j])*gaussian(times[1:j]+times[j+1:])
                   for j in range(1,len(times)))

    @lru_cache(None)
    def raw(times):
        n=len(times)
        return sum(hidden(tuple(t for i,t in enumerate(times) if i not in subset))*
                   gaussian(tuple(times[i] for i in subset))
                   for k in range(0,n+1,2) for subset in combinations(range(n),k))

    def cumulant(*ts):
        ts=tuple(sorted(ts))
        if len(ts)<4:
            return raw(ts)
        a,b,c,d=ts
        return raw(ts)-raw((a,b))*raw((c,d))-raw((a,c))*raw((b,d))-raw((a,d))*raw((b,c))
    return cumulant


def product_of(values):
    out=F(1)
    for value in values:
        out*=value
    return out


def solve(matrix, rhs):
    A=[list(row)+[b] for row,b in zip(matrix,rhs)]
    for j in range(len(A)):
        k=next(k for k in range(j,len(A)) if A[k][j])
        A[j],A[k]=A[k],A[j]
        pivot=A[j][j]
        A[j]=[v/pivot for v in A[j]]
        for i,row in enumerate(A):
            if i!=j:
                coeff=row[j]
                A[i]=[v-coeff*w for v,w in zip(row,A[j])]
    return [row[-1] for row in A]


def hankel_rank(moments, size):
    """Row-reduce the unshifted Hankel matrix using the supplied exact moments."""
    assert len(moments) == 2 * size - 1
    rows = [list(moments[i:i + size]) for i in range(size)]
    rank = 0
    for col in range(size):
        pivot = next((j for j in range(rank, size) if rows[j][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        for j in range(rank + 1, size):
            scale = rows[j][col] / rows[rank][col]
            rows[j] = [a - scale * b for a, b in zip(rows[j], rows[rank])]
        rank += 1
    return rank


def recover(cum, r):
    # gap g and step h both equal one. T=1+n, including coincident times at n=0.
    m=[(cum(0,0,1,1+n)-cum(0,0,0,1+n))/2 for n in range(2*r)]
    recurrence=solve([m[j:j+r] for j in range(r)],[-m[j+r] for j in range(r)])
    poly=recurrence+[F(1)]
    # The synthetic fixture has small rational nodes. In general use the pencil in the proof.
    grid={F(i,j) for j in range(2,33) for i in range(1,j)}
    nodes=sorted(x for x in grid if sum(z*x**n for n,z in enumerate(poly))==0)
    assert len(nodes)==r
    V=[[z**n for z in nodes] for n in range(r)]
    weights=solve(V,m[:r])
    S=[w/(z*(1-z)) for z,w in zip(nodes,weights)]
    B=solve(V,[cum(0,0,n) for n in range(r)])
    K=solve(V,[cum(0,0,0,n) for n in range(r)])
    C=[k+2*s for k,s in zip(K,S)]
    return nodes,S,B,C,m


def main():
    sources=[telegraph(F(1,4),-1,2),telegraph(F(1,2),-2,2),telegraph(F(4,5),-1,3)]
    cum=moment_oracle(sources,gaussian_variance=17)
    nodes,S,B,C,m=recover(cum,3)
    assert nodes==[x[0] for x in sources] and S==[4,16,9] and B==[2,0,6] and C==[2,0,12]
    upper = 5
    samples = [(cum(0,0,1,n+1) - cum(0,0,0,n+1)) / 2 for n in range(2 * upper - 1)]
    rank = hankel_rank(samples, upper)
    assert samples[:len(m)] == m and rank == len(nodes)
    for times in [(0,0,0,0),(0,2,3,7),(1,2,2,5),(3,3,8,8)]:
        a,b,c,d=times
        prediction=sum(z**(d-a)*(c0-2*s*z**(c-b)) for z,s,c0 in zip(nodes,S,C))
        assert cum(*times)==prediction
    for n in range(7):
        measured=cum(0,n)
        assert measured-sum(v*z**n for v,z in zip([2,4,3],nodes))==17*F(-2,3)**n

    repeated=moment_oracle([telegraph(F(2,3),-1,2)]*3)
    _,s,b,c,_=recover(repeated,1)
    count_lower=b[0]**4/(s[0]*c[0]**2)
    assert count_lower==3

    # Three-state refresh dynamics, symmetric amplitudes -2,0,2 with V=1.
    reset=(F(1,3), (F(-2),F(0),F(2)), (F(1,8),F(3,4),F(1,8)))
    binary=telegraph(F(1,3),-1,1)
    mreset=moment_oracle([reset]); mbinary=moment_oracle([binary])
    for t in range(10):
        assert mreset(0,t)==mbinary(0,t)==reset[0]**t
    _,sr,br,cr,_=recover(mreset,1)
    _,sb,bb,cb,_=recover(mbinary,1)
    assert sr==sb==[1] and br==bb==[0] and cr==[3] and cb==[0]
    assert mreset(0,0)==1
    return {"unit_lag_rates_as_decay_factors":[str(z) for z in nodes],
            "squared_variance_masses":list(map(str,S)),"third_order_masses":list(map(str,B)),
            "bias_squared_masses":list(map(str,C)),"number_of_contrast_lags":len(m),
            "model_order_check":{"hankel_size":upper,"contrast_values":len(samples),"rank":rank},
            "matched_Gaussian_covariances":7,"sharp_minimum_at_repeated_rate":str(count_lower),
            "identical_covariance_example":{"variance":"1","decay_factor":"1/3",
            "fourth_bias_mass_binary":str(cb[0]),"fourth_bias_mass_three_state":str(cr[0])}}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
