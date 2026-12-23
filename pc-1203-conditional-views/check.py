"""Rational finite checks for cross-chart forecasts and assignment tests."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

bits = range(2)
half = Q(1,2)


def sign_rule(weights, condition, event, threshold):
    live = [i for i,x in enumerate(weights) if x]
    if not live or any(condition[i] == '?' for i in live):
        return '?'
    use = [i for i in live if condition[i] == '+']
    if not use or any(event[i] == '?' for i in use):
        return '?'
    den = sum(weights[i] for i in use)
    num = sum(weights[i] for i in use if event[i] == '+')
    return '+' if num >= threshold*den else '-'


def semantic(weights, condition, event, threshold):
    measure = lambda P: sum(x for i,x in enumerate(weights) if P(i))
    mass = measure(lambda i: True)
    h = measure(lambda i: condition[i] == '+')
    if not mass or measure(lambda i: condition[i] != '?') != mass or not h:
        return '?'
    if measure(lambda i: condition[i] == '+' and event[i] == '?'):
        return '?'
    a = measure(lambda i: condition[i] == '+' and event[i] == '+')
    return '+' if Q(a,h) >= threshold else '-'


def guards():
    ct = 0
    for w in product(range(3), repeat=3):
        for h,f in product(product('+-?', repeat=3),repeat=2):
            for t in [0, half, 1]:
                assert semantic(w,h,f,t) == sign_rule(w,h,f,t)
                ct += 1
    assert sign_rule([1,0],'-+','++',0) == '?'
    assert sign_rule([1,1],'+-','+?',1) == '+'
    assert sign_rule([1,1],'++','+?',1) == '?'
    print('three-row guarded comparisons', ct)


def chart_test(loop, deterministic):
    # Side 0 stores a local pair, side 1 stores one global triple.
    rows = []
    for side,c in product(bits,bits):
        for r in product(bits,repeat=2+side):
            if not deterministic or len(set(r)) == 1:
                rows.append((side,c,r))
    n = len(rows)
    def obs(w):
        side,c,r = w
        return r[0],r[1+c*side]
    def conditional(w,d,keep):
        side,c,r = w
        return [i for i,(b,h,a) in enumerate(rows)
                if b == side and h == d and (a == r if keep else a[0] == r[0])]
    def move(w):
        return conditional(w,1-w[1],w[0])
    def local(w):
        return conditional(w,w[1],False)
    def avg(v,inds):
        return sum((Q(v[i]) for i in inds), Q(0))/len(inds)
    def start(c,side):
        return [i for i,(b,h,_) in enumerate(rows) if b == side and h == c]
    def images(v):
        for c in bits:
            for z in product(bits,repeat=2):
                yield [x if w[1] == c and obs(w) == z else 0 for w,x in zip(rows,v)]
            if not c or loop:
                yield [avg(v,move(w)) if w[1] == c else 0 for w in rows]
    # Column-space closure with exact pivot reduction.
    basis = {}
    def extend(v):
        v = list(map(Q,v))
        for i,b in basis.items():
            if v[i]:
                v = [x-v[i]*y for x,y in zip(v,b)]
        i = next((j for j,x in enumerate(v) if x),None)
        if i is not None:
            basis[i] = [x/v[i] for x in v]
    extend([1]*n)
    old = 0
    while old < len(basis):
        values = list(basis.values())
        for v in values[old:]:
            for u in images(v):
                extend(u)
        old = len(values)
    paths = all(avg(v,start(c,0)) == avg(v,start(c,1))
                for v in basis.values() for c in bits)
    assert paths == (deterministic or not loop)
    # A fixed assignment cannot produce a changed repeat, even for another q.
    if loop:
        for side in bits:
            p = Q(0)
            for i in start(0,side):
                def mismatch(k):
                    return int(obs(rows[i]) != obs(rows[k]))
                p += avg([avg([mismatch(k) for k in range(n)],move(w)) for w in rows],
                         move(rows[i]))/len(start(0,side))
            assert p == (0 if side or deterministic else half)
    # Full threshold language. Refine by valid edges and local T-posterior.
    col = [(w[1],obs(w)) for w in rows]
    while True:
        blocks = [[i for i,b in enumerate(col) if b == z] for z in dict.fromkeys(col)]
        def hist(I):
            return tuple(Q(len(set(I)&set(B)),len(I)) for B in blocks)
        signatures = [(z,hist(local(w)),hist(move(w)) if not w[1] or loop else ())
                      for z,w in zip(col,rows)]
        ids = {z:i for i,z in enumerate(dict.fromkeys(signatures))}
        if len(ids) == len(blocks):
            break
        col = [ids[z] for z in signatures]
    nested = all(hist(start(c,0)) == hist(start(c,1)) for c in bits)
    assert nested == deterministic
    target = [obs(w)[1] for w in rows]
    quote = [avg(target,move(w)) == half if not w[1] else False for w in rows]
    for i in start(0,0)+start(0,1):
        assert all(quote[k] for k in local(rows[i])) == (not rows[i][0] and not deterministic)
    print('return',loop,'deterministic',deterministic,'dimension',len(basis),
          'blocks',len(blocks),'paths',paths,'nested',nested)


def pr_models():
    P = list(product(bits,repeat=2))
    words = list(product(bits,repeat=4))
    def losses(w):
        return sum((w[x]^w[2+y]) != x*y for x,y in P)
    good = [w for w in words if losses(w) == 1]
    assert len(good) == 8 and min(map(losses,words)) == 1
    # Dual CHSH test for the upper side and explicit mixtures on the lower side.
    for v in [Q(0),Q(1,4),half,Q(3,4),Q(1)]:
        def prob(x,y,a,b):
            return (1+(1 if a^b == x*y else -1)*v)/4
        if v <= half:
            for (x,y),(a,b) in product(P,P):
                w = sum(t[x] == a and t[2+y] == b for t in good)
                assert 2*v*Q(w,8)+(1-2*v)/4 == prob(x,y,a,b)
        else:
            assert 2*(1-v) < min(map(losses,words))
        # Forward conditionals calculated from the four tables.
        dist = {(a,a):half for a in bits}
        for x,y,carry_a in [(0,0,True),(1,0,False),(1,1,True),(0,1,False)]:
            new = defaultdict(Q)
            for (first,t),mass in dist.items():
                law = [prob(x,y,t,k) if carry_a else prob(x,y,k,t) for k in bits]
                for k in bits:
                    new[first,k] += mass*law[k]/sum(law)
            dist = new
        wrong = dist[0,1]+dist[1,0]
        assert wrong == (1+v**4)/2 and sum(dist.values()) == 1
        print('visibility',v,'return mismatch',wrong)
    # Explicit simulated local decoding of both tests on all binary input laws
    # at the four deterministic vertices. Extend by linearity.
    for r in P:
        def E(s,t,a,b):
            return [Q(a == b == r[0]),half*(a == r[0]),half*(b == r[0]),
                    half*((a^b) == r[1])][2*s+t]
        for (s,t),a in product(P,bits):
            assert sum(E(s,t,a,b) for b in bits) == (half if s else Q(a == r[0]))
            assert sum(E(s,t,b,a) for b in bits) == (half if t else Q(a == r[0]))
            assert sum(E(1,1,b,a^b) for b in bits) == Q(a == r[1])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    guards()
    for loop,det in product([False,True],repeat=2):
        chart_test(loop,det)
    pr_models()
    print('finite checks passed')
