import proj as p, sys, numpy as np, time
from scipy import sparse as sp

p.init()
noise = float(sys.argv[1])
steps = int(sys.argv[2])
S = sp.load_npz("m200.npz")
T = sp.load_npz("T200.npz")
H = np.load("sizes.npy")


def neg(z):
    l, V = np.linalg.eigh(z)
    return (V * np.minimum(l, 0)[..., None, :]) @ V.swapaxes(-2, -1)


def mix(x):
    return S @ (T @ x)


def cone(d):
    r = np.empty_like(d)
    start = 0
    for i in [92, 76, 60]:
        n = np.sum(H == i)
        sl = slice(start, start + i * i * n)
        r[sl] = neg(d[sl].reshape(n, i, i)).ravel()
        start += i * i * n
    return r


import scale

r = float(sys.argv[3])
sc = scale.scale(p.x, p.m, r, float(sys.argv[4]))
s0 = 1 / np.sqrt(p.m)
ratio = sc / s0
s = sc
# reduce m200 matrix by congruence compensating within-flag triangles with a factor, retain omitted edge contribution
w = np.arange(1024)
A, B0, B1, C0, C1 = (w[:, None] >> 2 * np.arange(5) & 3).T


def diff(a, b, c):
    h = 1 * (a == b) + (a == c) + (b == c)
    return (h == 3) * 1.0 - (h == 1) * float(sys.argv[4])


adj = np.exp(-r * (diff(A, B0, C0) + diff(A, B1, C1)))
# compute scaling of rows before transformation
R = np.load("repr.npz")
gs = R["gs"]
ids = np.arange(1024)
canon = np.minimum(ids[:, None], ids[None, :]) * 1024 + np.maximum(
    ids[:, None], ids[None, :]
)
for g in gs[1:]:
    canon = np.minimum(
        canon,
        np.minimum(g[:, None], g[None, :]) * 1024 + np.maximum(g[:, None], g[None, :]),
    )
codes, num = np.unique(canon, return_counts=True)
from scipy.sparse.linalg import svds

T = (sp.diags(adj[codes // 1024] * adj[codes % 1024]) @ T @ sp.diags(ratio)).tocsr()
T0 = sp.diags(np.sqrt(num)) @ T
sig = svds(T0, k=1, return_singular_vectors=False)[0]
print("scale", sig, flush=True)
T = T / sig
if sys.argv[5] == "white":
    p.probs = lambda z: np.array([25 - 21 * z, 1 + 3 * z, 5 - z]) / 256
Q, a = p.affine(noise, s)
f = lambda x: x - Q @ (Q.T @ x)
x = a.copy()
u = np.zeros_like(p.F)
w = np.zeros_like(x)
v = mix(x) * 0
if len(sys.argv) > 6:
    t0 = np.load(sys.argv[6])
    x = a + f(t0["z"] / s)
    u = t0["u"]
    v = t0["v"]
    w = t0["w"]
X = x.copy()
t = time.time()
for i in range(steps + 1):
    lam = 0.65 if len(sys.argv) > 6 else 0.61
    u = neg(u + (p.F * X[p.d]) * lam)
    v = cone(v + mix(X) * lam)
    w = np.minimum(w + X * lam, 0)
    dual = p.ad(u) + T.T @ (S.T @ v) + w
    y = a + f(x - dual * lam)
    X = 2 * y - x
    if i % 100 == 0 or i in (1, 5, 10, 25, 50):
        rem = f(dual)
        print(
            i,
            "res %.6g min %.5g gap %.5g rel %.5g t%.2f"
            % (
                np.linalg.norm(y - x),
                min(y * s),
                a @ dual,
                (a @ dual) / len(p.I) + np.min(rem / (p.m * s)),
                time.time() - t,
            ),
            flush=True,
        )
        np.savez(
            f"{sys.argv[5]}{noise}_{r}.npz",
            z=y * s,
            u=u,
            v=v,
            w=w,
            ad=adj / sig**0.5,
            ratio=ratio,
        )
    x = y
