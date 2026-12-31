"""Integer checks for the flag argument. Python >=3.9, no dependencies."""
from math import comb,factorial
def moments(d):
    w=[(-1)**i*comb(d-1,i) for i in range(d)]
    f=[sum(c*i**p for i,c in enumerate(w)) for p in range(d+1)]
    m=[(f[p+1],f[p]) for p in range(d)]
    assert all(q==(0,0) for q in m[:d-2])
    (x,y),(u,v)=m[-2:]
    assert x*v-y*u==factorial(d-1)**2
    return m

def budgets(d):
    # Enumerate all layer widths with r0=1 and r1>=2.
    seen=0
    def chains(k):
        if k==0:
            yield ()
        for first in range(1,k+1):
            for tail in chains(k-first):
                yield (first,)+tail
    for w in chains(d-1):
        if w[0]<2:continue
        seen+=1
        L=max(2*d-1,3*d-6)
        depths=[0]+[i for i,r in enumerate(w,1) for _ in range(r)]
        direct=d+sum(depths[-2:])
        if direct>L:
            assert w==(2,)+(1,)*(d-3) and d>=5
            assert d+sum(depths[-3:-1])<=L
        if d>=6 and direct>3*d-7 and w[-1]!=1:
            assert w==(2,)+(1,)*(d-5)+(2,)
            assert d-1+2*depths[-1]==3*d-7
        if d>=6 and direct>3*d-7 and w[-1]==1:
            assert w[-2]==1 and d+sum(depths[-3:-1])<=3*d-7
    return seen

def product_table(d):
    # Actual integer trace words for A, uu*, vv*. Each entry is an integer pair.
    def mul(x,y):
        a,b=x
        c,e=y
        return (a*c-b*e,a*e+b*c)
    def conj(x):return (x[0],-x[1])
    u=[(1,0)]*d
    v=[((-1)**j*comb(d-1,j)*j,(-1)**j*comb(d-1,j)) for j in range(d)]
    def apply(X,M):
        if X==0:return [[(i*a,i*b) for a,b in row] for i,row in enumerate(M)]
        r=(u,v)[X-1]
        z=[tuple(map(sum,zip(*(mul(conj(r[i]),M[i][j]) for i in range(d)))))
           for j in range(d)]
        return [[mul(t,s) for s in z] for t in r]
    unit=[[(int(i==j),0) for j in range(d)] for i in range(d)]
    cnt=[0]*(2*d)
    def visit(M,k):
        if sum(M[i][i][1] for i in range(d)):
            cnt[k]+=1
        if k<2*d-1:
            for X in range(3):visit(apply(X,M),k+1)
    visit(unit,0)
    assert not any(cnt[:-1]) and cnt[-1]>0
    return cnt[-1]

def long_edge(d):
    # Core adjacency of a path, p at its last site. D=3|0><0|.
    # The leaf extension has couplings 1 and i, with first word R^r.
    for tail in (1,2):
        a=d-tail
        r=a-1
        v=[0]*(a-1)+[1]
        for i in range(r):
            assert v[0]==0
            v=[(v[j-1] if j else 0)+(v[j+1] if j+1<a else 0) for j in range(a)]
        assert v[0]==1 and (3*v[0])**2==3*(3*v[0]**2)
        assert 2*r+(1 if tail==1 else 2)+(2 if tail==1 else 3)==2*d-1

if __name__=='__main__':
    for d in range(3,6):print('d',d,'first length',2*d-1,'nonreal words',product_table(d))
    for d in range(3,65):moments(d);long_edge(d)
    print('integer moments and tight length bookkeeping: d=3..64')
    print('wide-root flags checked through d=17:',sum(map(budgets,range(3,18))))
