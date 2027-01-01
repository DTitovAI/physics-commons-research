"""Check first exterior and interior events using two recursions in opposite directions."""
from decimal import Decimal as D, getcontext
getcontext().prec = 90
e0, i0 = D(1)/4, D(1)/3

def residual(z, n, ext):
    # Exterior x -> x^2 - z. Interior inverse s -> (s-z)^2.
    if ext:
        x = e0-z
        for _ in range(n):
            if x <= 0:
                return -z
            x = x*x-z
        return x
    x = i0
    for _ in range(n):
        if x <= z:
            return -z
        x = (x-z)**2
    return x-z

def root(n, ext):
    hi = (e0 if ext else i0)**(2**n)
    lo = hi/16
    assert residual(lo,n,ext)>0 and residual(hi,n,ext)<=0
    for _ in range(240):
        mid = (lo+hi)/2
        if residual(mid,n,ext) > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2

lists=[]
for ext in (True,False):
    z = [root(n,ext) for n in range(9)]
    assert all(v>w for v,w in zip(z,z[1:]))
    if not ext:
        for n,delta in enumerate(z):
            s, skip = delta, delta/3
            for _ in range(n):
                new = skip.sqrt()+delta
                assert skip < s < new
                s,skip = s.sqrt()+delta,new
            assert abs(s-i0)<D('1e-65')
            assert skip < i0 < skip.sqrt()+delta
    lists.append(z)
# Perturbation by z in a high power can round away at this precision.
# This tests approximate event locations only.
ordered=sorted([(v,'E' if i==0 else 'I') for i,seq in enumerate(lists) for v in seq], reverse=True)
assert all(a[0] > b[0] for a,b in zip(ordered,ordered[1:]))
print('Order for rho=2, lambda=1/2, indices 0..8:', ''.join(k for v,k in ordered))
print('Forward/inverse crossings and skipped-branch interlacing OK')
