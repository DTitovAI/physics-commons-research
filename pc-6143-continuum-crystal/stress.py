"""Finite adversarial tests for normalization, disconnected support and the slow tail."""
from itertools import combinations, permutations, product
from math import factorial
from fractions import Fraction as Q

def kernel(n):
    # One particle per slot with two positional basis states in each.
    # Use a correlated complex amplitude, keep integer arithmetic for its Gram matrix.
    slots = tuple(range(n))
    f = {bits:complex(1+sum(bits)**2, sum((j+2)*x for j,x in enumerate(bits)))
         for bits in product((0,1),repeat=n)}
    amp = {tuple(2*i+bits[i] for i in perm):a for bits,a in f.items()
           for perm in permutations(slots)}
    total = sum(int((a*a.conjugate()).real) for a in f.values())
    for k in range(1,n+1):
        gram = {}
        for word,c in amp.items():
            gram.setdefault(word[k:],{})[word[:k]]=c
        raw = {}
        for terms in gram.values():
            for x,c in terms.items():
                for y,d in terms.items():
                    key = (x,y)
                    raw[key]=raw.get(key,0)+c*d.conjugate()
        tr = 0
        for (x,y),c in raw.items():
            s={i//2 for i in x}
            assert s == {i//2 for i in y} and len(s)==k
            def fill(v,b):
                a = dict(zip(sorted(set(slots)-s),b))
                a.update((t//2,t%2) for t in v)
                return tuple(a[i] for i in slots)
            direct=sum(f[fill(x,b)]*f[fill(y,b)].conjugate()
                       for b in product((0,1),repeat=n-k))
            assert c == factorial(n-k)*direct
            if x==y:
                tr+=int(c.real)
        assert tr == factorial(n)*total
        # Applying N!/(N-k)! to raw/(N!*total) yields the factorial trace.
        assert Q(tr,factorial(n-k)*total)==factorial(n)//factorial(n-k)
    return len(amp)

def failures():
    # At 3w=1 there are three compatible points without an arc of width w.
    marks = [0,1,2]
    assert all(min((i-j)%3,(j-i)%3)<=1 for i,j in combinations(marks,2))
    assert all(max((i-j)%3 for i in marks)>1 for j in marks)
    # Recurrent defects at positive density. Compare one shell with a summable tail.
    for l in (16,64,256,1024):
        copies = list(range(l,2*l,4))
        assert sum(Q(1,j+1) for j in copies)>=Q(1,8)
        assert sum(Q(1,(j+1)**2) for j in copies)<=Q(1,4*l)
    # Same diagonal on two components does not fix phase without connectedness.
    assert (1*1,1*1)==(1*1,(-1)**2) and 1*1!=1*(-1)

if __name__=="__main__":
    print("ordered amplitudes for n=2,3,4", [kernel(i) for i in (2,3,4)])
    failures()
    print("all bra-ket blocks and traces verified, arc and tail failure tests passed")
