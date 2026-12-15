"""Exact finite regression of the unnormalized Taylor coefficients."""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as F
from math import comb, prod


def must(condition):
    if not condition:
        raise ArithmeticError("regression failed")


def setup(m,n,utilities=False):
    E = list(combinations(range(m),2))
    ix = {e:i for i,e in enumerate(E)}
    zero = (0,)*len(E)

    def add(p,q):
        return tuple(a+b for a,b in zip(p,q))

    def mon(es):
        l = list(zero)
        for u,v in es:
            l[ix[min(u,v),max(u,v)]] += 1
        return tuple(l)

    @lru_cache(None)
    def odd(r):
        mask = 0
        for d,(x,y) in zip(r,E):
            if d%2:
                mask ^= (1<<x) | (1<<y)
        return mask

    @lru_cache(None)
    def moment(r):
        if odd(r):
            return F(0)
        if r == zero:
            return F(1)
        inc = [[] for _ in range(m)]
        for d,(i,j) in zip(r,E):
            inc[i] += [j]*d
            inc[j] += [i]*d
        t = min((i for i in range(m) if inc[i]),key=lambda i:len(inc[i]))
        R = tuple(0 if t in e else u for e,u in zip(E,r))
        return pair(R,tuple(sorted(inc[t])))

    @lru_cache(None)
    def pair(R,L):
        if not L:
            return moment(R)
        # Normalized spherical Wick formula. Pair the first occurrence.
        a=L[0]
        total=F(0)
        for j,b in enumerate(L[1:],1):
            H = R if a==b else add(R,mon([(a,b)]))
            total += pair(H,L[1:j]+L[j+1:])
        return total/(n+len(L)-2)

    @lru_cache(None)
    def splits(r):
        groups = {}
        for t in product(*(range(x+1) for x in r)):
            u = tuple(x-y for x,y in zip(r,t))
            c = prod(comb(x,y) for x,y in zip(r,t))
            groups.setdefault(odd(t),[]).append((t,u,c))
        return groups

    def delta(a,b,r):
        if odd(a)^odd(b)^odd(r):
            return F(0)
        z = splits(r)
        ab=add(a,b)
        return sum(c*moment(t)*moment(add(ab,u)) for t,u,c in z[0])-sum(
            c*moment(add(a,t))*moment(add(b,u)) for t,u,c in z.get(odd(a),[]))

    def all_monomials(top):
        return [mon(c) for k in range(1,top+1) for c in combinations_with_replacement(E,k)]

    def batch():
        o=all_monomials(3)
        bymask={}
        for r in [zero]+all_monomials(4):
            if sum(r)<=bin(odd(r)).count('1')//2+2:
                bymask.setdefault(odd(r),set()).add(r)
        euler4=[r for r in all_monomials(4) if not odd(r) and sum(r)>2]
        bundles = {}
        for i,(j,k) in enumerate(E):
            for order in (4,7):
                for e in E:
                    if e==(j,k):
                        continue
                    r=mon([(j,k)]*order+[e])
                    bundles.setdefault(odd(r),set()).add(r)
        pairs = count = extra = 0
        first = {}
        for a,b in combinations_with_replacement(o,2):
            mask=odd(a)^odd(b)
            nonzero=[]
            for r in bymask[mask]:
                x = delta(a,b,r)
                must(x>=0)
                if x>0:
                    nonzero.append(sum(r))
                count+=1
            if not nonzero:
                ua = {i for e,w in zip(E,a) if w for i in e}
                ub = {i for e,w in zip(E,b) if w for i in e}
                must(not odd(a) and not odd(b) and not ua&ub)
                for r in euler4:
                    x=delta(a,b,r)
                    must(x>=0)
                    if x>0:
                        nonzero.append(sum(r))
            must(nonzero)
            k=bin(mask).count('1')//2
            first[min(nonzero)-k] = first.get(min(nonzero)-k,0)+1
            for r in bundles.get(mask,()):
                must(delta(a,b,r)>=0)
                extra+=1
            pairs+=1
        print("sites, dimension, pairs, through k+2, extra bundles:",m,n,pairs,count,extra)
        print("first strict order minus k:",sorted(first.items()))

    def cases():
        def v(*es):
            return mon(es)
        # k = 1 and both products are nonconstant. The second includes an odd pair.
        a,b = v((0,1),(0,1)),v((1,2))
        r=v((1,2),(0,2),(0,2))
        x=delta(a,b,r)
        must(x>0)
        print("shared vertex, doubled bridge:",x)
        b=v((2,3))
        r=v((0,1),(0,2),(1,3))
        must(delta(a,b,r)>0)
        print("disjoint supports, three-edge replacement path:",delta(a,b,r))
        for d in (2,8,24,64):
            h=v(*([(0,1)]*d+[(1,2)]*2))
            z=v((0,2),(0,2))
            response=(n*moment(add(h,z))/moment(h)-1)/(n-1)
            must(response==F(d,d+n)*F(2,2+n))
        print("four increasing-degree checks passed")

    if utilities:
        return mon,odd,moment,delta,all_monomials
    cases()
    if m==4:
        batch()


if __name__=='__main__':
    for dim in (3,5):
        setup(4,dim)
    print("PASS. No thermal truncation used. This tests finite coefficients only.")
