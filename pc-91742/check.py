"""High-precision finite checks for the paired-pole construction.
Python 3, mpmath 1.3.0. No external data. The theorem is analytic.
"""
from fractions import Fraction as F
import mpmath
from mpmath import mp

mp.dps = 125
delta = F(1, 10000)
B = F(3, 2)*delta+324*delta/(1-3*delta)
assert B < F(33, 1000) and 4*B < F(1, 2) and 24*B < 1


def dot(u,v):
    return mp.fsum(x*y for x,y in zip(u,v))


def path(q, height):
    # Multiplication in a reorthogonalized basis with alternating signs.
    omega = [x*y for x,y in zip(q,height)]
    b = mp.sqrt(mp.fsum(omega))
    Q = [[mp.sqrt(z)/b for z in omega]]
    diag, off = [], []
    for j in range(len(q)):
        v = [x*y for x,y in zip(q,Q[j])]
        diag.append(dot(v,Q[j]))
        if j:
            off.append(dot(v,Q[j-1]))
        if j+1 < len(q):
            for _ in range(2):
                for a in Q:
                    h = dot(v,a)
                    v = [x-h*y for x,y in zip(v,a)]
            nv = mp.sqrt(dot(v,v))
            Q.append([-x/nv for x in v])
    return diag, [-b]+off


def schur(a,b,k):
    # Diagonal and off-diagonal entries of a symmetric tridiagonal matrix.
    v = a[k]
    if k:
        u = a[0]
        for j in range(1,k):
            u = a[j]-b[j-1]**2/u
        v -= b[k-1]**2/u
    if k+1 < len(a):
        u = a[-1]
        for j in range(len(a)-2,k,-1):
            u = a[j]-b[j]**2/u
        v -= b[k]**2/u
    return v


def count(a,b):
    u = a[0]
    cnt = int(u < 0)
    for j in range(1,len(a)):
        u = a[j]-b[j-1]**2/u
        assert u != 0
        cnt += int(u < 0)
    return cnt


def trial(l, mixed=False):
    p = 2*l+1
    t = [4*mp.sin(mp.pi*j/p)**2 for j in range(l+1)]
    w = [mp.mpf(0)]+[t[j]-t[j-1] for j in range(1,l+1)]
    y = [mp.mpf(1)]
    for r in range(l):
        y.append(y[-1]/(10000+(6131*r if mixed else 0)))
    params = [w[:l-i+1] for i in range(l+1)]
    for i,x in enumerate(params):
        x[0] = -x[1] if i < l else -y[l]
    R = l+1+l*l//4

    def rows(eta):
        centers, a, b, D, G = [], [], [], [], []
        for i,x in enumerate(params):
            n = l-i
            assert all(w[r]/2 <= x[r] <= 3*w[r]/2 for r in range(1,n+1))
            centers.append(len(a))
            if i:
                b.append(-eta)
            a.append(x[0])
            G.append(mp.mpf(1))
            D.append(x[1]/y[i] if n else mp.mpf(1))
            q,h = [],[]
            for j in range(2,n+1,2):
                v = x[min(j+1,n)]
                q.append(y[i+j]*x[j]/v)
                h.append(x[j]+v)
            if q:
                d,e = path(q,h)
                b.extend(e)
                a.extend(d)
                D.extend([mp.mpf(1)]*len(q))
                G.extend([eta]*len(q))
        assert len(a)==len(D)==len(G)==R and len(b)==R-1
        return centers,a,b,D,G

    def tune(eta):
        # Iterate with the inverse limiting difference Jacobian, solving
        # all scalar Schur equations of the *joined* matrix simultaneously.
        for step in range(100):
            centers,a,b,D,G = rows(eta)
            change = []
            worst = mp.mpf(0)
            for i,k in enumerate(centers):
                errors = []
                for r in range(l-i+1):
                    A = [aj+t[r]*gj+y[i+r]*dj for aj,gj,dj in zip(a,G,D)]
                    errors.append(schur(A,b,k))
                worst = max(worst,max(map(abs,errors)))
                inc = [s-v for v,s in zip(errors,errors[1:])]
                change.append([-errors[0]-(inc[0] if inc else 0)]+inc)
            if worst < mp.mpf("1e-81"):
                return a,b,D,G,step,worst
            for x,c in zip(params,change):
                for r,z in enumerate(c):
                    x[r] += z
        raise AssertionError("tuning did not converge")

    unjoined = tune(mp.mpf(0))
    eta = y[-1]/103
    a,b,D,G,steps,res = tune(eta)
    assert max(b)<0 and min(G)>0 and min(D)>0

    # Solve all but the first equation of the zero sector from the far end.
    v = [u+d for u,d in zip(a,D)]
    for j in range(R-2,-1,-1):
        v[j] -= b[j]**2/v[j+1]
    assert abs(v[0]) < mp.mpf("1e-74")
    u = [mp.mpf(1)]
    for j in range(R-1):
        u.append(-b[j]*u[-1]/v[j+1])
    assert min(u)>0
    mass = [d*c*c for d,c in zip(D,u)]
    ring = [g*c*c for g,c in zip(G,u)]
    spring = [-h*c*d for h,c,d in zip(b,u,u[1:])]
    assert min(mass+ring+spring)>0
    # Reassemble directly from physical weights. No free diagonal is used.
    radial = [v+w for v,w in zip([0]+spring,spring+[0])]
    off = [-v/mp.sqrt(m*d) for v,m,d in zip(spring,mass,mass[1:])]
    assert max(abs(off[j]-b[j]/mp.sqrt(D[j]*D[j+1])) for j in range(R-1)) < mp.mpf("1e-70")
    eps = y[-1]*mp.mpf("1e-18")
    totals = [0]*(l+1)
    for m in range(l+1):
        a0 = [(h+t[m]*g)/d for h,g,d in zip(radial,ring,mass)]
        for h in range(l+1):
            at = [x-(1-y[h]) for x in a0]
            below = count([z+eps for z in at],off)
            above = count([z-eps for z in at],off)
            assert below==max(0,h-m) and above==max(0,h+1-m)
            totals[h] += (1 if m==0 else 2)*(above-below)
    assert totals==list(range(1,p+1,2))
    print("ell",l,"mixed",mixed,"vertices",p*R,"steps",unjoined[-2],steps,
          "max residual",mp.nstr(res,4),"counts",totals)


if __name__ == "__main__":
    print("mpmath",mpmath.__version__,"dps",mp.dps,"B",B)
    for l in range(1,8):
        trial(l)
    trial(6,True)
