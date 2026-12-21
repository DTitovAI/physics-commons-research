"""Finite checks for the list construction. Standard library, no files read."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from functools import lru_cache
from math import prod


def clog(x):
    assert type(x) is int and x > 0
    return (x-1).bit_length()


def numeric_certificate(n,h,k):
    # Upper bound (1) by 2^(-2).
    m=16*h
    q=m*m
    b=clog(q)
    r=128*h*h*(m*b+1)
    D=4*h*r
    ell=k//(64*h*h)
    assert Q(1,m)+Q(m-1,2*q)<Q(1,8*h)
    assert m*k*b+D-r*ell <= -2
    # delta^{-1} <= 2^A. Bound natural log of prefactor (4) by
    # log2(2Dn^2) + n log2(context) + M_n log2(grid).
    A=n*(clog(4*h)+m*b)+clog(2*n)
    context=2+max(clog(k)+m*b,(m-1)*k*b)
    # 1+kq^m <= 2^(1+clog(k)+mb). Grid size <= 2^(A+3).
    u=clog(2*D*n*n)+n*context
    v=n*(1+clog(k)+m*b)+clog(A+3)
    bound=1+max(clog(u),v)
    # log(prefactor) <= 2^bound. L delta^2/2 >= 2^exponent.
    exponent=ell-2*A-1
    assert exponent>=bound+2 and bound>=1
    assert Q(1)-Q(3,4*h)>1-Q(1,h)
    print("N",n,"h",h,"k",k,"log2 L",ell,"log-prefactor exponent <=",bound,
          "penalty exponent >=",exponent,"distance >=",1-Q(3,4*h))


# A small comparison game, separate from the large existence certificate.
# Two sites, two coordinates, two shifts (0,w), two symbols.
bits=(0,1)
words=tuple(product(bits,repeat=2))
labels=(None,)+tuple(product(bits,repeat=3))
lists=(words[:3],words[1:])
def mean(seq):
    seq=list(seq)
    return sum(seq,Q())/len(seq)
def replace(s,i,x):
    return s[:i]+(x,)+s[i+1:]


def compare(seed):
    def payoff(s):
        a,b=(labels.index(x) for x in s)
        return Q((seed*(a+1)*(b+3)+a*a+3*a*b*b+b**3)%17,16)
    def query(s,i,fun):
        return max(mean(fun(replace(s,i,(j,s[i][j],z))) for z in bits) for j in bits)
    def reveal(s,i,fun,ws):
        return (fun(replace(s,i,None))+mean(fun(replace(s,i,w)) for w in ws))/2
    @lru_cache(None)
    def relaxed(s):
        if 'new' in s:
            return reveal(s,s.index('new'),relaxed,words)
        moves=[query(s,i,relaxed) for i,x in enumerate(s) if x in words]
        return max(moves) if moves else payoff(s)
    @lru_cache(None)
    def actual(s):
        moves=[query(s,i,actual) for i,x in enumerate(s) if x in words]
        moves += [reveal(s,i,actual,ws) for i,x in enumerate(s) if x=='new' for ws in lists]
        return max(moves) if moves else payoff(s)
    deviation=max(abs(mean(relaxed(replace((other,other),i,w)) for w in ws)
                      -mean(relaxed(replace((other,other),i,w)) for w in words))
                  for other in words+labels for i in bits for ws in lists)
    for s in product(('new',)+labels+words,repeat=2):
        assert actual(s)<=relaxed(s)+s.count('new')*deviation
    root=('new','new')
    return actual(root)-relaxed(root)


def paths():
    # Condition on both sites succeeding. Choose order from both words.
    # Query the second site using the first observed symbol.
    table=tuple(product(bits,repeat=4))
    settings=tuple(product(bits,repeat=2))
    groups={}
    for pair in product(table,repeat=2):
        w=tuple(tuple(t[2*j]^t[2*j+1] for j in bits) for t in pair)
        first=w[0][0]^w[1][1]
        j=w[1-first][0]
        z=pair[first][2*j]
        a=(j,z)
        j=z^w[first][1]
        b=(j,pair[1-first][2*j])
        queries=(b,a) if first else (a,b)
        groups.setdefault((w,queries),[]).append(pair)
    assert len(groups)==64
    tests=0
    for (w,qs),rows in groups.items():
        assert len(rows)==4
        for inputs in product(settings,repeat=2):
            observed=Counter(tuple(t[2*i+b] for t,(i,b) in zip(pair,inputs)) for pair in rows)
            support=[bits if i!=j else (z^(b*word[i]),)
                     for word,(j,z),(i,b) in zip(w,qs,inputs)]
            assert len(observed)==prod(map(len,support))
            assert all(observed[x]*len(observed)==len(rows) for x in product(*support))
            tests+=1
        # A check that wrongly demanded two independent answers at the
        # same unqueried coordinate would fail in every path group.
        u=1-qs[0][0]
        pairs={(t[2*u],t[2*u+1]) for t,_ in rows}
        assert len(pairs)==2 and {a^b for a,b in pairs}=={w[0][u]}
    return tests


if __name__=='__main__':
    numeric_certificate(1,2,2**20)
    numeric_certificate(100,100,2**44)
    gaps=[compare(seed) for seed in range(1,17)]
    assert max(gaps)>0
    print("two-site adaptive reward tables",len(gaps),"largest actual minus revealed",max(gaps))
    print("joint marginal checks conditional on revealed words and query path",paths())
    print("Finite illustrations and size bounds only.")
