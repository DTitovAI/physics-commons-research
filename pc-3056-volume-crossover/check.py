"""Small-system checks with rational arithmetic, independent of the limiting estimates."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import exp

p = F(1, 8)
h = 1-p
assert h**4/2 < exp(-1) < h**2/2

def label_test():
    # Condition on arbitrary transport colors and mechanical signs. All unaffected
    # intensities are then fixed. Enumerate the two relay colors and pair state.
    def histogram(a):
        H = Counter()
        for i, j, u, v in product(range(8), range(8), (-1,1), (-1,1)):
            d = F(1, 16)
            g = 1 if (i,j)[a] == 0 else d
            single = F(g,2)
            joint = F(1-g,2)
            assert single + joint == F(1,2)
            b = int(u == v)
            H[u,v,single,single,joint,F(1 if b else d,2)] += 1
        return H
    assert histogram(0) == histogram(1)
    # Directed relay changes are labeled by their increments.
    for j in range(8):
        assert sum((j+k)%8 == 0 for k in range(1,8)) == int(j != 0)
    print("relay and precursor intensity histograms agree, 256 local states each")

def solve(A):
    # Sparse Gaussian elimination on a positive definite system after weighting.
    n = len(A)
    for k, row in enumerate(A):
        a = row[k]
        assert a > 0
        for j in list(row):
            row[j] /= a
        for i in range(k+1,n):
            r = A[i]
            if k not in r:
                continue
            x = r.pop(k)
            for j,y in row.items():
                if j > k:
                    r[j] = r.get(j,0)-x*y
    z = [F(0)]*n
    for k in reversed(range(n)):
        z[k] = A[k].get(n,F(0))-sum(y*z[j] for j,y in A[k].items() if k<j<n)
    return z

def sample(m, rho, a, lam, star=False):
    D,r,d = rho**a, rho**2, rho**4
    edges = [(i,0) for i in range(1,m)] if star else [(i,(i+1)%m) for i in range(m)]
    states = list(product(range(2**m),range(2),range(2)))
    rows, mu = [], []
    for i,(x,c,b) in enumerate(states):
        k = bin(x).count("1")
        mu.append(p**(k+c)*h**(m+1-k-c)/2)
        R = {i:lam*(1 if b else d)}
        def jump(y,C,B,w):
            j = 4*y+2*C+B
            assert i != j
            R[j] = R.get(j,0)-w
            R[i] += w
        for u,v in edges:
            if (x>>u ^ x>>v)&1:
                jump(x^(1<<u)^(1<<v),c,b,D)
        for u in range(m):
            jump(x^(1<<u),c,b,r*(h if x>>u&1 else p))
        jump(x,1-c,b,(1 if x&1 else d)*(h if c else p))
        jump(x,c,1-b,F(1) if c else d)
        rows.append(R)
    assert sum(mu)==1
    assert all(mu[i]*w==mu[j]*rows[j][i] for i,R in enumerate(rows) for j,w in R.items())
    q = m*p*r+(p+1+lam)*d
    assert rows[0][0]==q and mu[0]==h**(m+1)/2
    n = len(rows)
    z = solve([{**R,n:F(1)} for R in rows])
    assert all(sum(w*z[j] for j,w in R.items())==1 for R in rows)
    tau = sum(w*t for w,t in zip(mu,z))
    rem = D*(tau-mu[0]/q)
    trial = [int(x!=0 and x%2==0 and c==b==0) for x,c,b in states]
    avg = sum(u*w for u,w in zip(trial,mu))
    cost = sum(w*trial[i]*sum(v*trial[j] for j,v in rows[i].items()) for i,w in enumerate(mu))
    assert rem>=D*avg**2/cost>0
    return float(rem)

if __name__ == "__main__":
    label_test()
    print("M topology lambda rho ; scaled residual a=0, a=1")
    for m,star,L in [(3,False,1),(4,False,1),(4,True,2),(5,False,F(3,2))]:
        for s in (4,16,64):
            vals = [sample(m,F(1,s),a,L,star) for a in (0,1)]
            print(m,"star" if star else "ring",L,F(1,s),*(round(t,7) for t in vals))
    print("24 exact solves with detailed balance, residual check and variational lower bound")

def stress_checks():
    # Non-diagonal K with eigenvalues 1 and 103/100.
    c = F(103,100)
    K = [[F(203,200),-F(3,200),0],[-F(3,200),F(203,200),0],[0,0,F(1)]]
    S = [[F(203,200)/c,F(3,200)/c,0],[F(3,200)/c,F(203,200)/c,0],[0,0,F(1)]]
    def mul(A,v):
        return [sum(t*x for t,x in zip(row,v)) for row in A]
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    assert c*h**4/2 < exp(-1) < h*h/(2*c)
    v = [F(3),F(-2),F(1)]
    w = mul(S,v)
    V = dot(w,v)
    assert mul(K,w)==v and V/c<=dot(w,w)<=V
    total = [F(0)]*3
    for mask in product((0,1),repeat=3):
        single = [s*x for s,x in zip(mask,w)]
        coef = mul(K,single)
        assert mul(S,coef)==single
        comp = [t-x for t,x in zip(v,coef)]
        assert mul(S,comp)==[(1-s)*x for s,x in zip(mask,w)]
        primal = [s*x for s,x in zip(mask,v)]
        for empty in (0,1):
            # Either all three transport bits vanish, or at least one is active.
            prob = (h**3 if empty else 1-h**3)
            emask = tuple(empty*s for s in mask)
            prob *= (h/2)**sum(mask)*(1-h/2)**(3-sum(mask))
            dual = mul(K,[s*x for s,x in zip(emask,w)])
            total[0] += prob*dot(dual,mul(S,dual))
        # For the protected set use its separate product mask distribution.
        P = h*h/2
        prob = P**sum(mask)*(1-P)**(3-sum(mask))
        total[1] += prob*dot(primal,w)
        total[2] += prob*dot(primal,mul(S,primal))
    assert total[0]<=c*h**4/2*V and total[1]==P*V and total[2]<=c*P*V
    print("nonlocal projection identities and crossing margins checked for 8 masks")

if __name__ == "__main__":
    stress_checks()

def threshold_check():
    from math import comb
    P = F(49,128)
    def protected(chi,m):
        def val(k):
            x = F(k,m)
            return x/(chi-(chi-1)*x)
        return sum(comb(m,k)*P**k*(1-P)**(m-k)*val(k) for k in range(m+1))
    # Alternating partial sums strictly bracket exp(-1).
    from math import factorial
    hi = sum(F((-1)**k,factorial(k)) for k in range(15))
    lo = hi - F(1,factorial(15))
    for chi in [F(10657,10000),F(10658,10000),F(11,10)]:
        limit = P/(P+chi*(1-P))
        M = 8 if chi==F(11,10) else 64
        sample = protected(chi,M)
        err = chi*(chi-1)*P*(1-P)/M
        assert limit <= sample <= limit+err
        if chi<F(10658,10000):
            assert hi<limit and chi*h**4/2<lo
        else:
            assert limit<lo
        if chi==F(11,10):
            assert limit+err<lo
        print("contrast",chi,"sites",M,"protected fraction",round(float(sample),10),"limit",round(float(limit),10))
    print("rational contrast bracket and finite counterexample margin verified")

if __name__ == "__main__":
    threshold_check()
