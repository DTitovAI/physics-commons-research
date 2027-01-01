"""Exact finite stress tests for the ray proof. Python 3.9+. No sampling."""
from itertools import product
from fractions import Fraction as R
from collections import Counter
from math import ceil

def row(sequence):
    v = r = 0
    yield r,v
    for a in sequence:
        r += a
        v += 2-a
        yield r,v

def ray():
    # Physical heights at -1,0,1 from the actual counts at -2,...,2.
    pairs = list(row(()))+[(r,2*u-r) for u in (1,2) for r in range(2*u+1)]
    tested = 0
    for a,b,c,d,e in product(pairs,repeat=5):
        left,right = c
        # Each pair is in global (left,right) coordinates.
        ql1 = b[1]-left
        ql2 = a[1]-b[0]
        qr1 = d[0]-right
        qr2 = e[0]-d[1]
        assert ql1+qr1 == b[1]+d[0]-sum(c)
        assert ql2-ql1 == a[1]+c[0]-sum(b)
        assert qr2-qr1 == c[1]+e[0]-sum(d)
        tested += 1
    return tested

def splice():
    # Crossings include ties of the previous v or of the current r.
    n = eq = bad_if_lower = 0
    for seq in product(range(3),repeat=3):
        rows = list(row(seq))
        for (ra,va),(rp,vp) in product(rows,repeat=2):
            if va<=vp:
                continue
            for a,p in product(range(5),repeat=2):
                if a>p:
                    continue
                qa,qp,j = ra-a,rp-p,rp-a
                assert qp<=j<=qa
                for load in range(4):
                    # Worst allowable former and next fluxes.
                    prior = qa+load-1
                    successor = qp+1-load
                    s,t = j-prior+load,successor-j+load
                    assert max(s,t)<=1
                    n += 1
                    eq += int(ra==rp or a==p)
                    bad_if_lower += int(min(s,t)<0)
    assert eq>0 and bad_if_lower>0
    return n,eq,bad_if_lower

def renew():
    hit = [R(1),R(2,3)]
    for _ in range(100):
        hit.append((2*hit[-1]+hit[-2])/3)
    for k,p in enumerate(hit):
        assert 1-p == (1-(-R(1,3))**k)/4
    return len(hit)

def coupling():
    # Exhaust all small bounded superadditive couplings to test the variance bound.
    count = 0
    for law in product(range(3),repeat=2):
        y = [R(a+b,4) for a,b in product(law,repeat=2)]
        def mean(x):
            return sum(x,R(0))/len(x)
        def var(x):
            return mean([(v-mean(x))**2 for v in x])
        prev = [R(a,2) for a in law]
        assert var(y)==var(prev)/2
        for z in product(*[[R(j,4) for j in range(int(t*4),5)] for t in y]):
            assert var(z)<=var(prev)/2 + 2*(mean(z)-mean(prev))
            count += 1
    return count

def constants():
    # Reduced inequalities valid from h=1, including rounding of q controls.
    tested=0
    for gamma in (R(1,2),R(1,10),R(1,37),R(1,5000)):
        D,K = int(512/gamma)+1,int(8/gamma)+1
        for h in (1,2,8,128,4096):
            N = D*h
            T = K*N
            assert N*N - R(N,8)*ceil(R(N,4)) - R(h*h,8)>h
            assert 8*h*h-R(h*h,8)>h*h+R(h*(h+1),2)+R(h*h,8)
            assert 14*h-gamma*(R(N,8)-1)+1 < -1-h
            assert 4*N*N+(14*h+1)*T-gamma*T*(T+1)/2+R(h*h,8)<0
            tested+=1
    return tested

if __name__ == '__main__':
    print('Physical ray identities:',ray())
    print('Splices, ties, failures of a binary lower constraint:',splice())
    print('Renewal targets:',renew())
    print('Variance tests:',coupling())
    print('Scale and rounding tests:',constants())
    print('Finite checks passed. Infinite-volume conclusions use the proof.')
