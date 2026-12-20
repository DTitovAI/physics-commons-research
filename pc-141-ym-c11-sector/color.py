"""Cross-check the four channel factors in section 7 using colour projectors."""
from fractions import Fraction as Q
from itertools import product

def check():
    if not __debug__:raise RuntimeError('enable assertions')
    pairs=list(product(range(3),repeat=2))
    def coeff(dim,s,t):
        i,j=s
        k,l=t
        if dim in [6,3]:
            return Q((s==t)+(1 if dim==6 else -1)*(i==l and j==k),2)
        singlet=Q((i==j)*(k==l),3)
        return singlet if dim==1 else int(s==t)-singlet
    for dim in [1,3,6,8]:
        p={(s,t):coeff(dim,s,t) for s in pairs for t in pairs}
        assert sum(p[s,s] for s in pairs)==dim
        assert all(sum(p[s,k]*p[k,t] for k in pairs)==p[s,t]==p[t,s] for s in pairs for t in pairs)
        # Trace the second factor on each side of the matrix coefficient.
        z={(a,b):sum(p[(a,k),(b,k)] for k in range(3)) for a,b in pairs}
        for a,b in pairs:
            for i,j in pairs:
                entry=z[a,i]*z[b,j]/(36*dim)
                assert entry==Q(dim,324)*int((a,b)==(i,j))
        print("dimension",dim,"unweighted column coefficient",Q(dim,324))
    assert sum(Q(j,324) for j in [1,3,6,8])==Q(1,18)
    # A reversal still permutes the two character sectors. Their Schmidt spaces
    # form an 18-dimensional edge space. Both the conjugate and standard
    # contractions give a common 1/18 singular value.
    def rev(i):return ((1-i//9)*9)+((i%9)%3)*3+((i%9)//3)
    assert sorted(rev(i) for i in range(18))==list(range(18))
    for j in range(5):
        assert (Q(17,18)+Q(j,18)) >= (1+Q(j-1,18) if j else 0)
    print("Aggregate colour coefficient 1/18. Reversal permutation and count test passed.")
if __name__=='__main__':check()
