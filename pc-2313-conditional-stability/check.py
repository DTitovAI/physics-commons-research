"""Numerical diagnostics, Numpy only. Logs in nats. Run with assertions on."""
from collections import defaultdict
import math
import numpy as np


def entropy(p):
    return -math.fsum(t * math.log(t) for t in p if t)


def cycle(m):
    dist = defaultdict(float)
    f = lambda i: .5 + math.cos(2 * math.pi * i / m)/8
    u = math.sin(math.pi / m)
    for i in range(m):
        for a in (0, 1):
            for b in (0, 1):
                p = f(i) - (a+b-1)*math.sin(math.pi*(2*i+1)/m)/8
                assert .25 <= p <= .75
                for c, w in enumerate([1-p, p]):
                    dist[((i+a) % m, (i+b) % m, c, i)] += w/(4*m)
    assert abs(math.fsum(dist.values()) - 1) < 1.e-12

    def h(*labels):
        p = defaultdict(float)
        for k, w in dist.items():
            p[tuple(k[j] for j in labels)] += w
        return entropy(p.values())
    x = h(0,2)-h(0) - h(0,1,2)+h(0,1)
    y = h(1,2)-h(1) - h(0,1,2)+h(0,1)
    z = h(0,3)+h(1,3)-h(3)-h(0,1,3)
    g = h(2,3)-h(3) - h(0,1,2)+h(0,1)
    assert abs(z) < 1.e-12 and max(x,y) <= u*u/3 + 1.e-12
    assert 0 < min(x,y) and g >= u*(1-u)/64 - 1.e-12
    print("%5d   %.7e  %.7e  %.6f" % (m, x+y, g, g/math.sqrt(x+y)))


def red(r, all_labels, labels):
    """Trace out the complement, also allowing permutations."""
    order = [all_labels.index(j) for j in labels]
    k = 2**len(labels)
    order += [i for i in range(len(all_labels)) if i not in order]
    axes = order + [i+len(all_labels) for i in order]
    s = r.shape[0]//k
    return r.reshape([2]*len(axes)).transpose(axes).reshape(k,s,k,s).trace(axis1=1,axis2=3)


def lift(r, labels, output):
    order = labels + ''.join(j for j in output if j not in labels)
    return red(np.kron(r, np.eye(2**(len(order)-len(labels)))), order, output)


def power(r, w):
    v, u = np.linalg.eigh(r)
    assert min(v) > 0
    return (u * np.exp(w*np.log(v))) @ u.conj().T


def H(r, labels):
    return entropy(np.linalg.eigvalsh(red(r,'ABCD',labels)))


def G(r, x, target, w):
    return power(red(r, target, target), w) @ lift(
        power(red(r, target, x), -w), x, target)


def norm2(x):
    return float(np.vdot(x,x).real)


def diagnostics(r, special):
    """Test (4)-(6), the derivative signs and the order-sensitive step."""
    x = H(r,'AC')+H(r,'AB')-H(r,'A')-H(r,'ABC')
    y = H(r,'BC')+H(r,'AB')-H(r,'B')-H(r,'ABC')
    z = H(r,'AD')+H(r,'BD')-H(r,'D')-H(r,'ABD')
    g = H(r,'CD')-H(r,'D')-H(r,'ABC')+H(r,'AB')
    assert min(x,y,z) >= -1.e-10
    T = math.sqrt(x)+math.sqrt(y)+2*math.sqrt(z)
    eta = .19
    assert g <= min(x,y)-math.log(1-eta)+4*T/math.sqrt(eta)
    if special:
        assert g <= y + 4*T
    quad = [(0.5+1j*t, .01*math.pi/2/math.cosh(math.pi*t)**2)
            for t in np.linspace(-6,6,1201)]
    assert abs(sum(q for w,q in quad)-1) < 1.e-11
    AD = red(r,'ABCD','AD')
    BD = red(r,'ABCD','BD')
    ABD = red(r,'ABCD','ABD')
    def rec(w):
        return lift(G(AD, 'D', 'AD', w), 'AD', 'ABD')
    zerr = [(norm2(rec(w) @ lift(power(BD,w),'BD','ABD') - power(ABD,w)), w)
            for w, q in quad]
    assert sum(v*q for (v,w),(_,q) in zip(zerr,quad)) <= z+1.e-8
    i = min(range(len(quad)), key=lambda i:zerr[i][0])
    assert zerr[i][0] <= z+1.e-8
    K = lift(rec(quad[i][0]), 'ABD','ABCD')
    out = K @ lift(red(r,'ABCD','BCD'),'BCD','ABCD') @ K.conj().T
    s = red(out,'ABCD','ABC')
    for labels in ['BC','A']:
        assert np.allclose(red(s,'ABC',labels),red(r,'ABCD',labels))
    a = red(r,'ABCD','A')
    sac = red(s,'ABC','AC')
    comm = norm2(lift(a,'A','AC') @ sac - sac @ lift(a,'A','AC'))
    if special:
        assert comm < 1.e-20
    abc = red(r,'ABCD','ABC')
    ab = red(r,'ABCD','AB')
    for weight in (0.,eta):
        u = (1-weight)*abc+weight*lift(ab,'AB','ABC')/2
        ac,bc = [red(u,'ABC',l+'C') for l in 'AB']
        tr = lambda w: lift(G(ac,'A','AC',w),'AC','ABC')
        tb = lambda w: lift(G(bc,'B','BC',w),'BC','ABC')
        left = lambda w: tr(w) if weight else lift(G(sac,'A','AC',w),'AC','ABC')
        test = lambda w: np.trace(s @ np.linalg.solve(left(w),tb(w))).real
        errors = np.zeros(5)
        wrong = 0
        for w,q in quad:
            p = lift(power(ab,w),'AB','ABC')
            a1, b1, l = tr(w), tb(w), left(w)
            E = power(u,w)
            X = b1-a1
            if not weight:
                cross = np.trace(s @ np.linalg.solve(l,a1))
                naive = np.trace(power(sac,1-w) @ power(ac,w))
                wrong = max(wrong,abs(cross-naive))
            errors += q*np.array([norm2(E-a1@p),norm2(E-b1@p),norm2(X@p),
                                  np.trace(s @ X.conj().T @ X).real,
                                  np.trace(s @ np.linalg.solve(l,b1)).real-1])
        assert errors[0] <= x+1.e-8 and errors[1] <= y+1.e-8
        assert errors[2] <= (math.sqrt(x)+math.sqrt(y))**2 + 1.e-8
        assert errors[3] <= 2*T**2+1.e-8
        h = 1.e-5
        deriv = (test(h)-test(-h))/(2*h)
        assert deriv <= 2*errors[4]+1.e-7
        assert g <= y+deriv-math.log(1-weight)+1.e-7
        if not weight:
            assert (wrong < 1.e-8 if special else wrong > 1.e-6)
    print("order test:", "commuting" if special else "noncommuting",
          "and quadrature checks OK")


if __name__ == '__main__':
    print("    m   x+y            g              g/sqrt(x+y)")
    for m in [6,8,16,32,64,128,256,512,1024,2048]:
        cycle(m)
    rng = np.random.default_rng(20261218)
    X = rng.normal(size=(16,16)) + 1j*rng.normal(size=(16,16))
    r = X @ X.conj().T + .23*np.eye(16)
    r = r/np.trace(r)
    diagnostics(r, False)
    Z = np.diag([1.]*8+[-1.]*8)
    diagnostics((r+Z@r@Z)/2, True)
    Q = lift(power(red(r,'ABCD','A'),-.5),'A','ABCD')
    diagnostics(Q@r@Q/2, True)
