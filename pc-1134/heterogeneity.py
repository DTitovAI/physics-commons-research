"""Second-pass checks. Exact tests for fixtures, not proofs of infinite limits."""
from fractions import Fraction as F
from itertools import permutations, product

def solve_affine(f, n, gauge=False):
    # A single period maps x to Mx+b. Recover by probing the affine map.
    b = f([F(0)]*n)[0]
    cols = [f([F(i == k) for i in range(n)])[0] for k in range(n)]
    a = [[int(i == k)+b[i]-cols[k][i] for k in range(n)]+[b[i]]
         for i in range(n)]
    if gauge:
        a[-1] = [F(1)]*n + [F(0)]
    for k in range(n):
        p = next(i for i in range(k,n) if a[i][k])
        a[p], a[k] = a[k], a[p]
        d = a[k][k]
        a[k] = [y/d for y in a[k]]
        for i in range(n):
            if i != k and a[i][k]:
                c = a[i][k]
                a[i] = [y-c*z for y,z in zip(a[i],a[k])]
    x = [row[-1] for row in a]
    y, extra = f(x)
    assert y == x and (not gauge or sum(x)==0)
    return extra

def sample(p, order):
    n=len(p)
    def open_period(x):
        y=x[:]
        flow=[]
        for i in order:
            j=i+1
            if i==0:y[0]=F(4)
            if j==n:y[n]=F(1)
            e,f=y[i],y[j]
            y[i]=(1-p[i])*e+p[i]*f
            y[j]=(1-p[i])*f+p[i]*e
            flow.append(e-y[i])
        return y,flow
    def ring_period(x):
        # c_i is the covariance of current action with accumulated
        # integrated current at T=1. h=1/2, per jump Var(Q)=p/2.
        c=x[:]
        var=F(0)
        for i in order:
            j=(i+1)%n
            d=p[i]*(c[i]-c[j])
            var+=p[i]/2+d
            c[i]-=d+p[i]/2
            c[j]+=d+p[i]/2
        return c,var
    currents=solve_affine(open_period,n+1)
    assert len(set(currents))==1
    j=currents[0]
    k=solve_affine(ring_period,n,True)/n  # n=2L
    R=sum(1/x-1 for x in p)
    assert j==3/(1+R) and k==F(n,2)/R and k>0
    # Expose three incorrect shortcuts.
    assert j!=3/R and k+sum(p)/(2*n)!=k
    k_naive=sum(x/(1-x) for x in p)/(2*n)
    assert (k_naive==k)==(len(set(p))==1)
    return j,k

def heat():
    a,b,c=F(1,4),F(1,3),F(2,9)
    cases=set()
    for cells in product(((a,a),(b,b),(a,c)),repeat=3):
        p=sum(cells,())
        for perm in permutations(range(3)):
            for bits in product((0,1),repeat=3):
                first=tuple(2*i+bits[i] for i in perm)
                order=first+tuple(i^1 for i in first)
                j,k=sample(p,order)
                cases.add((p,order))
    assert len(cases)==27*6*8
    print('Exactly solved open/ring comparisons:',len(cases))
    print('Different exchange probabilities:',sum(len(set(p))>1 for p,o in cases))
    print('All negative controls matched their predictions.')
    # Four cells, AAAB. p_a=1/4, p_b=1/3 at each of the two contacts.
    # R=22, delta T=3. Use a schedule crossing the period origin.
    j,k=sample((a,)*6+(b,b),(5,2,7,0,4,3,6,1))
    assert (j,k)==(F(3,23),F(2,11))
    print('L=4, AAAB, delta T=3: J=',j,'GK=',k)

if __name__=='__main__':
    heat()
