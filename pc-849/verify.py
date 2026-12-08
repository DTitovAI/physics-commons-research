"""Small consistency checks for PC-849. Python 3.10+ with NumPy, assertions on."""
from itertools import product
from math import log, sqrt, asinh, ceil
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

def T(s, z):
    return np.array([[z, -s], [1., 0.]], dtype=complex)

def mon(v, z):
    a = np.eye(2, dtype=complex)
    for s in v:
        a = T(s, z) @ a
    return a

def B(v, phi):
    m = len(v)
    a = np.zeros((m, m), dtype=complex)
    for j, s in enumerate(v):
        a[j, (j+1) % m] += np.exp(1j*phi) if j == m-1 else 1.
        a[j, (j-1) % m] += s*(np.exp(-1j*phi) if j == 0 else 1.)
    return a

def h(v, z):
    return log(max(abs(np.linalg.eigvals(mon(v, z))))) / len(v)

def test_bloch():
    n = 0
    for m in range(1, 8):
        for v in product((-1, 1), repeat=m):
            phi = .617
            zeta = np.exp(1j*phi)
            for z in np.linalg.eigvals(B(v, phi)):
                a = mon(v, z)
                assert abs(np.linalg.det(a)-np.prod(v)) < 2e-8
                assert abs(np.trace(a)-(zeta+np.prod(v)/zeta)) < 2e-8
            for z in (0.742+.384j, 1.28+.56j, -1.41+.70j, 3.+.4j):
                multipliers = np.linalg.eigvals(mon(v, z))
                mu = multipliers[np.argmax(abs(multipliers))]
                hv = log(abs(mu))/m
                assert hv >= -1e-10
                small = np.linalg.svd(B(v, np.angle(mu))-z*np.eye(m),
                                      compute_uv=False)[-1]
                assert small <= 2*np.sinh(hv)+1e-9
                if abs(z) > 2:
                    assert hv+1e-9 >= asinh((abs(z)-2)/2)
                n += 1
            # Harnack entirely outside |z| <= 2.
            assert h(v, 3+.45j) <= (1+.45)/(1-.45)*h(v, 3)+1e-10
    print("Bloch phases on all 254 sign words of lengths 1 to 7 PASS")
    print(n, "singular-value comparisons, resolvent and disk inequalities PASS")

def bound(r, L, p):
    assert 1 <= p <= L and 1 <= r[0] <= sqrt(2)+1e-12
    assert all(0 < x <= sqrt(2)+1e-12 for x in r.values())
    assert all(1/3-1e-12 <= r[t+1]/r[t] <= 3+1e-12 for t in range(-L,L))
    def hit(s):
        return next((s*t for t in range(1, L+1) if r[s*t] <= 3.**(-p)), None)
    left, right = hit(-1), hit(1)
    if left is not None and right is not None:
        i, j = left, right
        assert j-i >= 2*p
        cap, branch = 60*L, 'both'
    else:
        i, j = (-L,0) if left is None else (0,L)
        cap, branch = 10*L*3**(2*p), 'one'
    val = r[j]/r[i]+r[i]/r[j]+3*r[i]*r[j]*sum(
         1/(r[t]*r[t+1]) for t in range(i,j))
    assert val <= cap*(1+1e-12)
    b = max(log(60*L)/(2*p),(2*p*log(3)+log(10*L))/L)
    assert log(val)/(j-i) <= b+1e-12
    m = j-i
    assert L <= ceil(L/m)*m <= 2*L
    return i, j, val, branch

def test_scale():
    # Take a Bloch eigenpair, normalize and shift to a maximizing site.
    count = 0
    for m in range(1, 7):
        for v in product((-1,1), repeat=m):
            ev, u = np.linalg.eig(B(v, .879))
            k = int(np.argmax(ev.real))
            z, f = ev[k], u[:, k]
            start = int(np.argmax(abs(f)))
            f = f / f[start]
            def entry(t):
                return f[(t+start) % m] * np.exp(.879j*((t+start)//m))
            L, p = 13, 3
            r = {t: np.linalg.norm([entry(t),entry(t-1)]) for t in range(-L,L+1)}
            for t in range(-L,L):
                assert abs(entry(t+1)+v[(t+start)%m]*entry(t-1)-z*entry(t)) < 1e-9
            i,j,val,_ = bound(r,L,p)
            a = mon([v[(t+start)%m] for t in range(i,j)], z)
            assert np.linalg.norm(a,2) <= val+1e-6
            count += 1
    print(count, "periodic bounded orbits and product estimates PASS")
    # Scalar stress paths need only satisfy the amplitude assumptions of (4).
    # They are not claimed to be sign-chain eigenstates.
    branches = set()
    for L in (4,9,20,40):
        for p in range(1,L+1):
            for lft,rgt in product((1.,1.4,2.2,2.97),repeat=2):
                r = {t: (lft if t < 0 else rgt)**(-abs(t)) for t in range(-L,L+1)}
                i,j,val,branch = bound(r,L,p)
                a = np.eye(2)
                for t in range(i,j):
                    d = r[t+1]/r[t]
                    a = np.array([[d, .7],[0, 1/d]]) @ a
                assert np.linalg.norm(a,2) <= val*(1+1e-12)
                branches.add(branch)
    assert branches == {'both','one'}
    print("Both threshold branches on synthetic scalar paths PASS")

def test_localization():
    for n in (2,3,7,32):
        j = np.arange(-n-2,n+3)
        f = lambda k: np.maximum(0,1-np.abs(k-j)/n)
        assert sum(f(0)**2) >= n/4
        assert abs(sum((f(1)-f(0))**2)-2/n) < 1e-10
    v = np.array([1,-1,-1,1,1,-1,1])
    D = np.diag(np.cumprod(v))
    a = np.diag(np.ones(len(v)-1),1)+np.diag(v[1:],-1)
    assert np.array_equal(a.T, D @ a @ D)
    print("Tent localization and adjoint conjugacy PASS")

if __name__ == "__main__":
    test_bloch()
    test_scale()
    test_localization()
