"""Finite tests independent of the interval arithmetic. Internal checks only."""
from math import exp, log, sqrt
from random import Random

assert __debug__
rng = Random(1179)


def solve(s, rows, caps):
    """One-price maximizations by bisection. Dilution is 1."""
    n = len(rows)
    prices = [0.]*n
    q = [1.]*len(s)
    for _ in range(3000):
        diff = 0.
        for i, row in enumerate(rows):
            old = prices[i]
            for h in row:
                q[h] -= old
            lo, hi = 0., sum(s[h] for h in row)/caps[i]
            if sum(s[h]/q[h] for h in row) > caps[i]:
                for _ in range(52):
                    v = (lo+hi)/2
                    if sum(s[h]/(q[h]+v) for h in row) > caps[i]:
                        lo = v
                    else:
                        hi = v
            else:
                hi = 0.
            prices[i] = (lo+hi)/2
            for h in row:
                q[h] += prices[i]
            diff = max(diff, abs(old-prices[i]))
        if diff < 1.e-10:
            break
    else:
        raise ArithmeticError('price tolerance')
    x = [v/c for v, c in zip(s, q)]
    for row, t, u in zip(rows, caps, prices):
        residual = sum(x[h] for h in row)-t
        assert residual < 1.e-8 and abs(u*residual) < 1.e-7
    return x, prices


def mirror(s, rows, caps, k):
    B = [max(s)*len(row) for row in rows]
    z = list(B)
    for count in range(k+1):
        q = [1.]*len(s)
        for row, v, t in zip(rows,z,caps):
            for h in row:
                q[h] += v/t
        x = [v/c for v,c in zip(s,q)]
        if count == k:
            return x
        for i,(row,t) in enumerate(zip(rows,caps)):
            z[i] = 1/(1/z[i]+(1-sum(x[h] for h in row)/t)/B[i])
            assert 0 < z[i] <= B[i]+1.e-9


def test():
    tests = positives = errors = n = 0
    for m in (4,8,12):
        for rep in range(12):
            n += 1
            supply = [rng.uniform(.08, 2) for _ in range(2)]
            s = [supply[i%2] for i in range(m)]
            rows = [tuple(i for i in range(m) if rng.random() < 2/m)
                    for _ in range(m+3)]
            rows = [j for j in rows if j]
            caps = [rng.uniform(.08, 1.7) for _ in rows]
            x, price = solve(s,rows,caps)
            for i, row in enumerate(rows):
                deleted, _ = solve(s, rows[:i]+rows[i+1:], caps[:i]+caps[i+1:])
                gain = sum(deleted[h] for h in row)-caps[i]
                assert abs(gain)>1.e-7
                active = price[i]>1.e-7
                tests += 1
                positives += int(active)
                assert (gain>0)==active
                # Negative control. Use the binding solution without deletion.
                errors += int((sum(x[h] for h in row) > caps[i]+1.e-7)!=active)
            for k in [1,10,250]:
                it = mirror(s,rows,caps,k)
                bound = 2*max(s)**2*sum(map(len, rows))*(log(k)+2)/k
                assert sum((u-v)**2 for u,v in zip(it,x))<=bound+1.e-9
            # One external resource and a user touching it and column zero.
            ext, _ = solve(s+[1000],rows+[(m,0)],caps+[.4])
            lhs = sum(s[h]*(ext[h]-x[h])**2/(ext[h]*x[h]) for h in range(1,m))
            assert lhs <= 2*max(s)+1.e-8
            # Lower response in the log metric for a different pair of inputs.
            w = [rng.uniform(-1,1) for _ in range(2)]
            q = [v*exp(w[h%2]) for h,v in enumerate(s)]
            y, _ = solve(q,rows,caps)
            lhs = sum(w[i%2]*(y[i]-x[i]) for i in range(m))
            rhs = sum(w[i%2]*(q[i]-s[i]) for i in range(m))
            assert lhs >= -rhs/8-1.e-7
    assert positives==errors and positives>0
    print('finite instances',n,'deleted-row tests',tests,'positive',positives)
    print('false negatives without deletion', errors)
    print('mirror bound, erased-neighbor comparison and response inequality passed')


if __name__ == '__main__':
    test()
