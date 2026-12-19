"""Classify the five-site equality case and test its tangent directions.
Requires the locked search files. All tests are exact. No outside inputs."""
from bounds import *
from fractions import Fraction
from math import comb
if not __debug__:raise RuntimeError('enable assertions')
def matches(cl):
    # Retain prefix identities, not just weight histograms.
    # Both collections have ten distinct prefixes by the equality proof.
    rows,B=mask_index(cl,10)
    for J in cl:
        if len(J)!=10:continue
        bottom={j:R(w) for j,w in zip(J,signature(4,J))}
        # Enumerate the five matching prefixes directly rather than updating counters.
        todo=0
        for keys in it.combinations(bottom,5):
            z=-1
            for a in keys:z&=B.get((a,bottom[a]),0)
            todo|=z
        while todo:
            h=todo&-todo;todo-=h
            L,C=rows[h.bit_length()-1]
            top=dict(zip(L,C))
            K=top.keys()&bottom.keys()
            assert len(K)==5 and all(top[j]==bottom[j] for j in K)
            yield tuple(sorted(3*j+(2 if j in K else int(j in bottom)) for j in top.keys()|bottom.keys()))
def independent_mod7(J):
    # t = 3 (mod 7) satisfies t^2=t-1, hence z=-t=4 mod 7.
    # Fourier columns on {0,1}^5, plus the five weight-one unit vectors.
    cols=digits(5)[list(J)]
    rows=np.array(list(it.product(range(2),repeat=5)))
    F=np.array([1,4,2])[(rows@cols.T)%3]
    A=np.c_[F,np.eye(32,dtype=np.int64)[:,[1,2,4,8,16]]]
    for i in range(20):
        k=next(j for j in range(i,32) if A[j,i])
        A[[i,k]]=A[[k,i]]
        A[i]=(A[i]*pow(int(A[i,i]),-1,7))%7
        A[i+1:]=(A[i+1:]-A[i+1:,i,None]*A[i])%7
    assert all(A[i,i]==1 for i in range(20))
    print('rank at least 20 by reduction modulo 7')
def gap(n,k):
    weights=[j for j in range(n+1) for _ in range(comb(n,j))]
    return Fraction(3**sum(weights[:k]),2**(n*k))
if __name__=='__main__':
    cl,_=extend3(small())
    opt=list(matches(cl))
    assert len(opt)==4
    I=opt[0]
    orbit=set(map(tuple,np.sort(syms(5)[:,I],axis=1).tolist()))
    assert all(J in orbit for J in opt)
    assert len(orbit)==2430
    print('one orbit, equality supports',len(orbit),'representative',I)
    independent_mod7(I)
    for n,k in [(5,14),(5,15),(6,23),(6,24)]:
        g=gap(n,k)
        assert all(g<=gap(n,j) for j in range(k+1))
        print('n, k',n,k,'squared gap >=',g)
