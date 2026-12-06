"""Small-system tests of the QND formulas in proof.md. Run with Python + NumPy.
The quadrature and matrix tests are diagnostics and carry no proof obligation.
"""
import numpy as np
from itertools import product
from functools import reduce


def norm(a):
    return float(np.sum(np.abs(np.linalg.eigvalsh(a))))


def act(d, a):
    return d[:, None] * a * d[None, :].conj()


def reduce_to(a, k):
    d = 2**k
    r = len(a)//d
    return np.einsum("aibi->ab", a.reshape(d, r, d, r))


def tensor(xs):
    return reduce(np.kron, xs)


def ensemble(m, mix):
    bits = np.array(list(product(range(2), repeat=m)))
    plus = np.ones((2, 2), complex)/2
    # Include a symmetric entangled initial component.
    amps = np.exp(.19j * bits.sum(axis=1)**2) / np.sqrt(2**m)
    state = (1-mix)*tensor([plus]*m) + mix*np.outer(amps, amps.conj())
    return bits, plus, state


def collective(m, mix, tau, J, order, subdiv=1):
    bits, r, a = ensemble(m, mix)
    K = bits.sum(axis=1)
    short = np.array([0, 1, 1, 2])
    a2 = reduce_to(a, 2)
    delta = norm(a2 - np.kron(r, r))
    # Integrate in the physical record coordinate. The tails start at least
    # ten observation standard deviations from every signal mean.
    X, W = np.polynomial.legendre.leggauss(order)
    edges = np.arange(-10, int(np.ceil(2*m*np.sqrt(tau)))+10+1/subdiv, 1/subdiv)
    nodes = (edges[:-1,None]+(1+X[None,:])/(2*subdiv)).ravel()
    weights = np.tile(W/(2*subdiv), len(edges)-1)
    av = np.zeros((4, 4), complex)
    D = var = probability = 0.
    for x, h in zip(nodes, weights):
        # x = Y/sqrt(t). The occupation amplitudes come before normalization.
        d = np.exp(K*x*np.sqrt(tau) - (1+1j*J)*K**2*tau)
        out = act(d, a)
        tr = np.trace(out).real
        w = h*tr*np.exp(-x*x/2)/np.sqrt(2*np.pi)
        if w < 1e-24:
            continue
        probability += w
        out /= tr
        post = np.diag(out).real
        spread = post @ ((K-post@K)**2)
        two, one = reduce_to(out, 2), reduce_to(out, 1)
        av += w*act(np.exp(1j*J*short*x*np.sqrt(tau)), two)
        dist = norm(two-np.kron(one, one))
        assert abs(one[0, 1])**2 <= spread*(1/m+dist)+1e-11
        D += w*dist
        var += w*spread
    target = a2*np.exp(-.5*(1+J*J)*tau*(short[:, None]-short[None, :])**2)
    assert abs(probability-1) < 2e-11
    assert norm(av-target) < 2e-11
    assert var <= .25/tau+1e-10
    assert .25-delta <= D+.25*np.sqrt((D+1/m)/tau)+1e-10
    return D


def local(m, mix, t, J, rng):
    bits, r, a = ensemble(m, mix)
    gamma = 1.3
    ys = rng.normal(size=m)*np.sqrt(t) + 2*np.sqrt(gamma)*t*rng.integers(2, size=m)
    phases = rng.normal(size=m)
    K = bits.sum(axis=1)
    d0 = np.exp(np.sqrt(gamma)*(bits@ys)-gamma*t*K)
    d = d0*np.exp(-1j*(J*t*K**2/m+bits@phases))
    out = act(d, a)
    direct = reduce_to(out, 2)/np.trace(out)
    unrotated = act(d0, a)
    unrotated /= np.trace(unrotated)
    assert np.max(np.abs(np.diag(out)/np.trace(out)-np.diag(unrotated))) < 1e-12
    # Rebuild the reduction one complementary bit string at a time.
    b = np.zeros((4, 4), complex)
    for j in range(2**(m-2)):
        ix = np.arange(4)*2**(m-2)+j
        u = bits[ix, :2].sum(axis=1)
        ell = bits[j, 2:].sum()
        phase = J*t*(u*u+2*u*ell)/m + bits[ix, :2]@phases[:2]
        b += act(np.exp(-1j*phase), unrotated[np.ix_(ix, ix)])
    assert norm(direct-b) < 1e-11
    if mix == 0:
        gs = []
        for y in ys:
            q = act(np.array([1., np.exp(np.sqrt(gamma)*y-gamma*t)]), r)
            gs.append(q/np.trace(q))
        assert norm(reduce_to(unrotated, 2)-tensor(gs[:2])) < 1e-11
    # Compare the joint update with first measuring and discarding the rest.
    drest = np.exp(np.sqrt(gamma)*(bits[:, 2:]@ys[2:])-gamma*t*bits[:, 2:].sum(axis=1))
    prior = reduce_to(act(drest, a), 2)
    tag = bits[::2**(m-2), :2]
    dtag = np.exp(np.sqrt(gamma)*(tag@ys[:2])-gamma*t*tag.sum(axis=1))
    sequential = act(dtag, prior)
    assert norm(sequential/np.trace(sequential) - reduce_to(unrotated, 2)) < 1e-11


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    rng = np.random.default_rng(3402)
    nl = nc = 0
    for m, mix, J in product((3, 4, 6), (0., .23), (-.8, .65)):
        for t in (.01, .4, 2.5, 8.):
            for _ in range(4):
                local(m, mix, t, J, rng)
                nl += 1
        for tau in (.01, .1, .5, 1.):
            D = collective(m, mix, tau, J, 16)
            nc += 1
            if m == 6 and mix == 0 and J == .65:
                coarse = collective(m, mix, tau, J, 16, 16)
                D = collective(m, mix, tau, J, 16, 32)
                assert abs(D-coarse) < 1e-6
                print(f"M=6, initial plus, J={J}, t/M={tau:.2f}, approximate D={D:.5f}")
    print(f"Passed {nl} local record tests and {nc} collective cases, with 4 two-grid comparisons.")
