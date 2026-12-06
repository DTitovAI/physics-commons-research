"""Finite-field trace algorithm and brute-force controls. Python 3 + NumPy.
P(x,y)=(x^2,0). The gate phase is x*x*y + u*y + v*x + 2*u.
Each row stores (a0,...,a_{L-1}, b0,...,b_{L-1}).
A word entry is (site, time, shift_a, shift_b, freq_a, freq_b).
Inputs are modest: signed int64 intermediates must fit.
"""
from itertools import combinations, product
import numpy as np

def step(z, L, p, odd, back):
    left = np.arange(odd, L, 2)
    right = (left + 1) % L
    x, y, u, v = (z[:, j] for j in (left, right, L+left, L+right))
    if back:
        x, y = (2*x-y) % p, (y-x) % p
        u, v = (2*(u-x*x)-v) % p, (v-u+x*x) % p
        out = (x, y, u, v)
    else:
        out = ((x+y) % p, (x+2*y) % p, (u+v+x*x) % p, (u+2*v) % p)
    for j, values in zip((left, right, L+left, L+right), out):
        z[:, j] = values
    phase = (x*x*y + u*y + v*x + 2*u).sum(axis=1)
    return -phase if back else phase

def evaluate(rows, word, L, p):
    assert L > 0 and L % 2 == 0
    z = rows.copy()
    q = np.zeros(len(z), dtype=np.int64)
    for j,t,h,k,r,s in reversed(word):
        j %= L
        assert t >= 0
        for _ in range(t):
            q += step(z,L,p,0,False)
            q += step(z,L,p,1,False)
        q += r*z[:,j] + s*z[:,j+L]
        z[:,j] = (z[:,j]+h) % p
        z[:,j+L] = (z[:,j+L]+k) % p
        for _ in range(t):
            q += step(z,L,p,1,True)
            q += step(z,L,p,0,True)
    return z, q % p

def solve(A,c,p):
    """Return a particular point and a column basis for Ax=c, or None."""
    D = A.shape[1]
    H = np.column_stack((A,c)) % p
    pivots = []
    for j in range(D):
        i = len(pivots)
        rows = np.flatnonzero(H[i:,j])
        if not rows.size:
            continue
        H[[i,i+rows[0]]] = H[[i+rows[0],i]]
        H[i] = H[i]*pow(int(H[i,j]),-1,p) % p
        v = H[:,j].copy()
        v[i] = 0
        H = (H - v[:,None]*H[i]) % p
        pivots.append(j)
    if H[len(pivots):,-1].any():
        return None
    free = sorted(set(range(D))-set(pivots))
    u = np.zeros(D, dtype=np.int64)
    u[pivots] = H[:len(pivots),-1]
    B = np.eye(D,dtype=np.int64)[:,free]
    B[pivots] = -H[:len(pivots),free] % p
    return u,B

def histogram(Q,l,c,p):
    """Exact histogram of x'Qx + l'x + c mod p by symmetric elimination."""
    out = [int(i==int(c)%p) for i in range(p)]
    while len(l):
        diag = np.flatnonzero(Q.diagonal())
        if len(diag):
            i = diag[0]
            Q[[0,i]] = Q[[i,0]]
            Q[:,[0,i]] = Q[:,[i,0]]
            l[[0,i]] = l[[i,0]]
        elif Q.any():
            i,j = np.argwhere(Q)[0]
            Q[:,i] = (Q[:,i]+Q[:,j]) % p
            Q[i] = (Q[i]+Q[j]) % p
            l[i] = (l[i]+l[j]) % p
            continue
        a, b = int(Q[0,0]), int(l[0])
        if a:
            v = Q[0,1:]
            inv = pow(a,-1,p)
            Q = (Q[1:,1:]-inv*np.outer(v,v)) % p
            l = (l[1:]-b*inv*v) % p
        else:
            Q,l = Q[1:,1:],l[1:]
        out = [sum(out[(j-a*x*x-b*x)%p] for x in range(p)) for j in range(p)]
    return out

def trace_counts(word,L,p=5):
    """The normalized result is sum_j counts[j]*exp(2*pi*i*j/p)/p**(2*L)."""
    D = 2*L
    E = np.eye(D,dtype=np.int64)
    i,j = np.triu_indices(D,1)
    rows = np.vstack((np.zeros((1,D),dtype=np.int64), E, -E, E[i]+E[j])) % p
    z,f = evaluate(rows,word,L,p)
    fixed = solve((z[1:D+1]-z[0]).T-E,-z[0],p)
    if fixed is None:
        return [0]*p
    u,B = fixed
    h = pow(2,-1,p)
    pos,neg = f[1:D+1], f[D+1:2*D+1]
    l = (pos-neg)*h % p
    Q = np.diag(((pos+neg)*h-f[0]) % p)
    Q[i,j] = Q[j,i] = (f[2*D+1:]-pos[i]-pos[j]+f[0])*h % p
    return histogram(B.T@Q@B % p, B.T@(l+2*Q@u) % p, u@Q@u+l@u+f[0],p)

def enumerated(word,L,p):
    D = 2*L
    out = np.zeros(p,dtype=np.int64)
    for start in range(0,p**D,16384):
        inds = np.arange(start,min(start+16384,p**D))
        rows = (inds[:,None]//p**np.arange(D)) % p
        z,f = evaluate(rows,word,L,p)
        out += np.bincount(f[np.all(z==rows,axis=1)],minlength=p)
    return out.tolist()

def tests():
    p = 5
    rows = np.array(list(product(range(p),repeat=4)))
    z = rows.copy()
    q = step(z,2,p,0,False)
    legs = np.column_stack((rows[:,:2]+p*rows[:,2:], z[:,:2]+p*z[:,2:]))
    for i,j in combinations(range(4),2):
        assert len(set(zip(legs[:,i],legs[:,j]))) == p**4
    assert not ((q+step(z,2,p,0,True))%p).any() and np.array_equal(rows,z)
    print('p=5: all six leg-pair bijections and phase inversion on 625 inputs passed')
    rng = np.random.default_rng(3654)
    for d in range(1,6):
        for _ in range(6):
            M = rng.integers(p,size=(d,d))
            Q = (M+M.T) % p
            Q[np.diag_indices(d)] = 0
            l = rng.integers(p,size=d)
            r = np.array(list(product(range(p),repeat=d)))
            vals = ((r@Q*r).sum(axis=1)+r@l+2) % p
            assert histogram(Q.copy(),l.copy(),2,p) == np.bincount(vals,minlength=p).tolist()
    print('30 zero-diagonal quadratic forms checked by enumeration')
    five = [(1,1,0,0,0,1)] + [(j,0,0,0,0,-b) for j,b in enumerate([1,2,1,1])]
    for L in (4,12,32):
        vals = trace_counts(five,L,p)
        assert vals[1:]==[vals[1]]*4 and vals[0]-vals[1]==5**(2*L-1)
        print('L=%d: five-point trace = 1/5' % L)
    A = (0,2,1,0,2,1)
    B = (1,0,2,1,1,0)
    def adj_projective(w):
        return w[:2]+tuple(-x for x in w[2:])
    words = [five,[A,B,adj_projective(A),adj_projective(B)],
             [A,adj_projective(A),B,adj_projective(B)], [A,B,A]]
    for _ in range(6):
        # Diagonal insertions, with all b frequencies canceled at time zero.
        w = [(int(rng.integers(4)),int(rng.integers(1,4)),0,0,
              int(rng.integers(p)),int(rng.integers(1,p))) for _ in range(2)]
        _,g = evaluate(np.eye(8,dtype=np.int64),w,4,p)
        w.extend((i,0,0,0,0,-int(x)) for i,x in enumerate(g[4:]) if x)
        words.append(w)
    for _ in range(20):
        w = [(int(rng.integers(2)),int(rng.integers(4)),*map(int,rng.integers(p,size=4))) for _ in range(3)]
        assert trace_counts(w,2)==enumerated(w,2,p)
    print('20 ordered ring words checked against all 625 states at L=2')
    for i,w in enumerate(words):
        vals = trace_counts(w,4)
        assert vals == enumerated(w,4,p)
        print('L=4, word %d: all 390625 inputs agree, counts'%i, vals)
    assert trace_counts(words[1],4) != trace_counts(words[2],4)
    print('All checks passed.')

if __name__ == '__main__':
    tests()
