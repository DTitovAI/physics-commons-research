"""Independent finite checks. Standard library, Python 3.9+. No limit inferred."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from collections import Counter

def scalar():
    getcontext().prec = 70
    for t in ("0.25","0.50","0.88","1","2","5"):
        lam = D(t)
        a = {k:(-lam*(D(k)-D(".5"))**2).exp() for k in range(-40,42)}
        p = {k:a[k]/sum(v for h,v in a.items() if (h-k)%2 == 0) for k in a}
        assert max(abs(p[k]-p[1-k]) for k in p) < D("1e-63")
        assert max(abs(p[k]-p[-k]*(2*lam*k).exp()) for k in range(-40,41)) < D("1e-63")
        h = sum(k*p[k]*(1 if k%2 else -1) for k in p)
        g = sum(p[k]*(-1 if (k//2)%2 else 1)*(-lam*k).exp() for k in p if k%2==0)
        r = (-2*lam).exp()
        b = prod(((1-r**j)/(1+r**j))**2 for j in range(1,501))
        s = prod(1-r**j for j in range(1,501) if j%4)
        assert max(abs(h-b),abs(g-s)) < D("1e-62")
        print("lambda",t,"mean difference",format(h,".15f"),"zero-loop weight",format(g,".15f"))

# Four sites labelled -1,0,1,2. Starting/ending tensors have been scaled
# by sqrt(q) on each cap with q=exp(lambda). Each cap gives weight 1 or q.
spins = list(product((-1,1),repeat=4))
def cap(s,q):
    if s[0]+s[1] or s[2]+s[3]:
        return 0
    return q**(int(s[0]<0)+int(s[2]<0))

def propagate(vec,i,q):
    out = Counter()
    for s,w in vec.items():
        if s[i]==s[i+1]:
            continue
        out[s] += w*q**(-s[i])
        out[s[:i]+(s[i+1],s[i])+s[i+2:]] += w
    return out

def slices(word,q):
    v = Counter({s:cap(s,q) for s in spins})
    yield v
    for i in word:
        v = propagate(v,i,q)
        yield v

def components(word):
    parent = list(range(4*(len(word)+1)))
    def root(x):
        while x != parent[x]:
            x = parent[x]
        return x
    def join(x,y):
        parent[root(x)] = root(y)
    for t in (0,4*len(word)):
        join(t,t+1)
        join(t+2,t+3)
    for j,i in enumerate(word):
        t = 4*j
        join(t+i,t+i+1)
        join(t+i+4,t+i+5)
        for b in range(4):
            if b not in (i,i+1):
                join(t+b,t+b+4)
    return [root(x) for x in range(len(parent))]

def finite():
    tests = 0
    for q in (F(2),F(3)):
        delta,field = (q+1/q)/2,(q-1/q)/4
        for s in spins:
            unlike = [i for i in range(3) if s[i]!=s[i+1]]
            diag = sum(q**(-s[i]) for i in unlike)
            assert diag == delta*len(unlike)-field*(s[0]-s[3])
            if s[0]!=s[3]:
                assert diag != delta*len(unlike)+field*(s[0]-s[3])
        for m in range(5):
            for word in product(range(3),repeat=m):
                labels = components(word)
                c = len(set(labels))
                forward = list(slices(word,q))
                back = list(slices(word[::-1],q))[::-1]
                for j,(f,g) in enumerate(zip(forward,back)):
                    for cut in range(1,4):
                        n = sum(k%2 for k in Counter(labels[4*j:4*j+cut]).values())
                        observed = Counter()
                        for s in spins:
                            observed[-sum(s[:cut])] += f[s]*g[s]
                        expected = {2*i-n:q**2*(q+1/q)**(c-n)*comb(n,i)*q**(2*i-n)
                                    for i in range(n+1)}
                        assert {k:v for k,v in observed.items() if v} == expected
                        tests += 1
    print("exact height histograms:",tests,"for all words through four rungs, two biases")

if __name__ == "__main__":
    finite()
    scalar()
