"""Exact checks for the one-edge formula. Python 3.9+ standard library."""
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
from itertools import product


def derivatives(d, p, mu, N):
    # Vertex numbering. Root 1 has d children, every other vertex d-1.
    # Each bond is named by its child. The distinguished bond is (1,d).
    # Use Boolean monomials in only the edges actually queried.
    scale = d * mu.denominator * p.denominator
    move = scale // d
    refresh = int(scale * mu)
    reset = int(scale * mu * p)
    assert reset == scale * mu * p and refresh == scale * mu

    def neighbors(x):
        if x != 1:
            yield x // d
        yield from range(d*x, d*x + d - int(x != 1))

    def depth(x):
        h = 0
        while x != 1:
            x //= d
            h += 1
        return h

    @lru_cache(None)
    def power(kind, n, x):
        # The n-th power of scale*L applied to distance or the signed cut flux.
        if not n:
            if kind == 'dist':
                return {frozenset(): depth(x)} if x != 1 else {}
            return {frozenset([d]): 1 if x == 1 else -1} if x in (1, d) else {}
        old = power(kind, n-1, x)
        res = defaultdict(int)
        for y in neighbors(x):
            edge = max(x, y)
            for poly, a in [(power(kind, n-1, y), move), (old, -move)]:
                for mask, v in poly.items():
                    res[mask | {edge}] += a*v
        for mask, v in old.items():
            res[mask] -= refresh * len(mask) * v
            for edge in mask:
                res[mask - {edge}] += reset * v
        return {m:v for m,v in res.items() if v}

    def moment(kind, n, x, insert):
        coeff = defaultdict(int)
        for mask,v in power(kind, n, x).items():
            coeff[len(mask | insert)] += v
        return sum((p**r * v for r,v in coeff.items()), Q(0)) / scale**n

    vals = []
    for n in range(1, N+1):
        direct = moment('dist', n, 1, set())
        via_cut = p if n == 1 else -(moment('flux', n-2, 1, {d})
                                      - moment('flux', n-2, d, {d}))/d
        assert direct == via_cut, (d,p,mu,n,direct,via_cut)
        vals.append(direct)
    power.cache_clear()
    return vals


def boundary_test(d,p,mu):
    # Exact two-variable restriction. Set u(o)=a(eta_e), u(z)=-a(eta_e)
    # and zero elsewhere. Other neighboring edges see their mean weight p.
    # Test the energy independently of the small-time calculation.
    def energy(a):
        e = p*(1 - 2*a[1])**2
        e += 2*(d-1)*p*((1-p)*a[0]**2 + p*a[1]**2)
        e += 2*d*mu*p*(1-p)*(a[1]-a[0])**2
        return e

    def val(x,y):
        return energy([Q(x),Q(y)])
    aa = (val(1,0)+val(-1,0))/2 - p
    cc = (val(0,1)+val(0,-1))/2 - p
    ac = (val(1,1)-val(1,-1)-val(-1,1)+val(-1,-1))/8
    det = aa*cc-ac**2
    assert aa>0 and det>0
    a = [-2*p*ac/det, 2*p*aa/det]
    v = energy(a)
    assert 0 < v == p-2*p*a[1] and a[0] != a[1]
    return v,a,energy


def fast_test():
    # Wired trees of depth n. Cell voltage is 1 across the two sets of leaves.
    # Each side has d-1 children in parallel, in series with their subtrees.
    checks = 0
    for d in [3,4,9,31]:
        c = Q(d-2,d)
        G = Q(d-1)
        for n in range(1,10):
            rt = sum(Q(1,(d-1)**i) for i in range(1,n+1))
            assert G*rt == 1 and G/(G+2)>c
            G = (d-1)*G/(1+G)
        assert c*c + 2*Q(d-2,d*d) == c
        # Compute the variance of the centered flux at one vertex
        # by enumeration of Bernoulli environments.
        for p in [Q(1,d-1), Q(1,5), Q(4,5)]:
            if d<=9:
                a = [Q(1)] + [-Q(1,d-1)]*(d-1)
                s = Q(0)
                for bits in product([0,1],repeat=d):
                    prob = p**sum(bits)*(1-p)**(d-sum(bits))
                    s += prob*sum((v-p)*z for z,v in zip(a,bits))**2
                assert s == p*(1-p)*sum(z*z for z in a)
            for m in [Q(1,10), Q(3), Q(100), Q(10**8)]:
                lo = p*c*d*m/(d*m+2*(1-p))
                hi = p*c*(1-2*(1-p)/(d*(m+2)))
                approx,_a,_e = boundary_test(d,p,m)
                assert 0<lo<hi<p*c and lo <= approx
                assert (p*c-lo)*m == 2*p*c*(1-p)*m/(d*m+2*(1-p))
                assert (p*c-hi)*m == 2*p*c*(1-p)*m/(d*(m+2))
                checks += 1
    return checks


def main():
    samples = 0
    for d,p,mu in product([3,4], [Q(1,5), Q(1,3), Q(1,2), Q(4,5)], [Q(1,7), Q(5,3)]):
        v = derivatives(d,p,mu,6)
        assert v[:2] == [p,-2*p/d]
        if (d,p,mu)==(3,Q(1,2),Q(1,7)):
            print('d=3, p=1/2, mu=1/7, first six derivatives:', *v)
        samples += len(v)
    print('Exact generator comparisons:', samples)
    rates = [Q(1,20),Q(1,2),Q(1),Q(4),Q(50)]
    ps = [Q(i,10) for i in range(1,10)]
    tests = 0
    for d in [3,4,9,31]:
        res = {(p,m): boundary_test(d,p,m) for p,m in product(ps,rates)}
        for p in ps:
            vals = [res[p,m][0] for m in rates]
            slopes = [(v-u)/(m-l) for u,v,l,m in zip(vals,vals[1:],rates,rates[1:])]
            assert all(x>y>0 for x,y in zip(slopes,slopes[1:]))
        for m in rates:
            for p,q in product(ps,ps):
                if p>=q:
                    continue
                vp,_,ep = res[p,m]
                vq,a,_ = res[q,m]
                r = (q-p)/(1-p)
                ta = [(1-r)*a[0]+r*a[1],a[1]]
                assert vp <= ep(ta) < p*vq/q
                tests += 1
    print('Strict thinning checks on the two-variable trial space:',tests)
    print('Strict growth and concavity on the trial space: OK')
    print('Fast-refresh consistency checks:', fast_test())
    print('These tests do not compute the infinite-tree speed.')


if __name__ == '__main__':
    main()
