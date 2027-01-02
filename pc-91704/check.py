"""Exact finite consistency tests. These tests do not certify the limiting argument."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from random import Random
from bisect import bisect_right

def weight(k, mode):
    # Include plateaus and jumps. The local equalities use no asymptotic.
    return (k, 2**(k.bit_length()-1), 1+k//5, 1+(k%3==2)+2*(k//3))[mode]

def compare(seed, mode):
    a = defaultdict(list)
    def xi(i, j, m):
        b = a[i,j]
        if not b:
            rng = Random(str((seed, i, j)))
            b.extend(rng.randrange(21, 10**15) for _ in range(1601))
        return b[m]
    # Finite deterministic positive durations in place of random clocks.
    def trial(y):
        arrivals = defaultdict(list)
        starts = defaultdict(list)
        sums = defaultdict(int)
        right = defaultdict(lambda:[0])
        L = defaultdict(lambda:1)
        L[0] += 1
        i = 0
        for t in range(1350):
            def end(j):
                u = xi(i,j,len(arrivals[i,j]))
                if y and j>i and not arrivals[i,j] and abs(i)<=6:
                    u = max(1,u//5)
                return sums[i,j]+F(u,weight(L[j],mode))
            m,p = end(i-1),end(i+1)
            assert m!=p
            j = i+1 if p<m else i-1
            assert min(m,p)>=max(sums[i,i+1],sums[i,i-1])
            sums[i,j] = min(m,p)
            starts[i,j].append(L[j])
            arrivals[i,j].append(t)
            right[i].append(right[i][-1]+int(j>i))
            L[j]+=1
            i=j
        return starts,right
    x,r = trial(0)
    y,R = trial(1)
    checks=nonzero=jumps=0
    for i in range(-8,9):
        q=min(len(r[i]),len(R[i]))-1
        assert all(r[i][k]<=R[i][k] for k in range(q+1))
        for j in (i-1,i+1):
            sign=1 if j>i else -1
            b,c=x[j,i],y[j,i]
            m=min(len(b),len(c))
            assert all(sign*(u-v)>=0 for u,v in zip(b,c))
            direct=F(0)
            for k in range(m):
                direct+=xi(j,i,k)*sign*(F(1,weight(c[k],mode))-F(1,weight(b[k],mode)))
            expanded=F(0)
            for s in range(1,max(b[:m]+c[:m],default=0)+1):
                h=bisect_right(b,s)
                g=bisect_right(c,s)
                if s<=q:
                    assert sign*(g-h)==R[i][s-1]-r[i][s-1]
                    checks+=1
                    nonzero+=int(g!=h)
                v=min(h,g,m)
                u=min(max(h,g),m)
                J=F(1,weight(s,mode))-F(1,weight(s+1,mode))
                expanded+=J*sum(xi(j,i,k) for k in range(v,u))
                jumps+=int(u>v and J>0)
            assert expanded==direct>=0
    return checks,nonzero,jumps

def main():
    # The credit fractions when clock separation is exactly the linear bound.
    for l,r,u,v in product(range(1,10),repeat=4):
        now=F(1,u)
        new=F(1,u+v)
        d=1/(F(1,l)+F(1,r))
        left,right=d*(now-new)/l,d*(now-new)/r
        assert left==(now-new)*F(r,l+r)
        assert right==(now-new)*F(l,l+r)
        assert new+left+right==now
    print("6561 positive-weight divisions checked exactly")
    vals=[compare(seed,mode) for seed in range(18) for mode in range(4)]
    t=tuple(map(sum,zip(*vals)))
    assert t[1]>500 and t[2]>100
    print("72 ordered pairs of finite paths, 1350 steps per path")
    print("arrival indices, nonzero count differences, nonzero jump contributions:",*t)
    print("local order, shifted arrival offsets and reciprocal-jump sums agree")
    for mode in range(4):
        for r in range(1,13):
            p,q=F(0),F(0)
            for m in range(1,50):
                p+=r*F(1,weight(r*m,mode))
                q+=sum(F(1,weight(k,mode)) for k in range(r*(m-1)+1,r*m+1))
                assert p<=q
    print("2352 block estimates for the barrier")
    # With a plateau the expression W(2)/2 misses even the first step.
    assert F(1,weight(2,2)) > F(1,2*weight(1,2))
    cases=0
    for i in range(2,10):
        for u in (1,3,9,20,100):
            Ti=(2**i)*u
            t=Ti//2
            for m in (Ti**2+1,Ti**2+Ti,Ti**3,Ti**5+1):
                e=m//Ti+1
                assert e>Ti and t*m+1<=t*Ti*(e+1)
                k=(t*Ti-1).bit_length()
                assert t*m+1<=(2**k)*(e+1)
                assert 2**k<=Ti**2
                cases+=1
    print("Earlier denominator-only bound rejected on a plateau.")
    print(cases,"dyadic comparisons for the late barrier")
if __name__=="__main__":
    main()
