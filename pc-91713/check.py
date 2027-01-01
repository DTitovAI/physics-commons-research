"""Finite checks of the pinching bounds. Requires Python 3 and NumPy."""
from fractions import Fraction as Q
from math import log2
import numpy as np

tol = 3e-9
rng = np.random.default_rng(91713)


def H(t):
    v = np.asarray(t).ravel()
    assert min(v) >= -tol
    v = v[v > 1e-14]
    return -float(v @ np.log2(v))


def S(t):
    assert np.max(abs(t-t.conj().T)) < tol
    return H(np.linalg.eigvalsh(t))


def gstate(m, n):
    mat = rng.normal(size=(m,n)) + 1j*rng.normal(size=(m,n))
    return np.linalg.qr(mat,mode='reduced')[0]


def letters(d, dims, weights, isos, px):
    # Isometries L -> B times a discarded environment.
    # Each element in 'out' is a list of subnormalized BR sector matrices.
    N, M = sum(d), sum(dims)
    D = np.repeat(np.array(weights)/d,d)
    out = []
    for V in isos:
        assert np.max(abs(V.conj().T@V - np.eye(N))) < tol
        amp = V.reshape(M,-1,N)*np.sqrt(D)
        blocks = []
        for u in np.split(amp,np.cumsum(dims)[:-1],axis=0):
            t = u.transpose(0,2,1).reshape(len(u)*N,-1)
            blocks.append(t @ t.conj().T)
        R = sum(np.einsum('ijik->jk',t.reshape(s,N,s,N)) for t,s in zip(blocks,dims))
        assert np.max(abs(R-np.diag(D)))<tol
        out.append(blocks)
    # Reference pinching on the actual outputs, with no assumptions on encoders.
    pinched, table = [],np.zeros((len(px),len(d),len(dims)))
    for x,blocks in enumerate(out):
        dec = []
        for j,(m,t) in enumerate(zip(dims,blocks)):
            a = np.zeros_like(t)
            for i,idx in enumerate(np.split(np.arange(N),np.cumsum(d)[:-1])):
                ix = (np.arange(m)[:,None]*N + idx).ravel()
                rr = np.ix_(ix,ix)
                a[rr] = t[rr]
                table[x,i,j] = t[rr].trace().real
            loss = S(a)-S(t)
            w = table[x,:,j].sum()
            assert -tol <= loss <= H(table[x,:,j])-H([w])+tol
            dec.append(a)
        pinched.append(dec)
    assert np.max(abs(table.sum(2)-weights))<tol
    joint = np.einsum('x,xij->ij',px,table)
    assert abs(joint.sum()-1) < tol
    letters_cost = sum(px[x]*(H(v)-H(v.sum(0))) for x,v in enumerate(table))
    def chi(states):
        avg = [sum(w*t for w,t in zip(px,group)) for group in zip(*states)]
        cond = sum(w*sum(S(t) for t in group) for w,group in zip(px,states))
        return sum(S(t) for t in avg)-cond, avg, cond
    orig,avg,cond = chi(out)
    pin,_,_ = chi(pinched)
    assert orig <= pin+letters_cost+tol
    kernel = np.log2(np.minimum(np.array(d)[:,None],dims)*dims)
    cap = H(joint)-H(weights)+float(np.sum(joint*kernel))
    assert pin <= cap+tol
    sB = sum(S(np.einsum('ijkj->ik',t.reshape(m,N,m,N))) for t,m in zip(avg,dims))
    perm = sB+H(D)-cond
    return orig,pin,perm,letters_cost


def probe():
    # Deliberately keep a coherent cross-block state in a single sector.
    eye = np.eye(3,dtype=complex)
    c,z,_,l = letters([1,2],[3],[.5,.5],[eye,np.diag([1,-1,-1])],[.5,.5])
    assert abs(c-1)<tol and abs(z)<tol and abs(c-z-l)<tol
    total = 0
    for d,dims in [([1,2],[1,2,3]),([1,1,2],[2,3]),
                   ([1,3,2],[1,3,1,1]),([2,3],[1,1,1])]:
        for env in [1,2,4]:
            if sum(dims)*env < sum(d):
                continue
            for _ in range(12):
                weights = rng.dirichlet(np.ones(len(d)))
                px = rng.dirichlet(np.ones(4))
                letters(d,dims,weights,[gstate(sum(dims)*env,sum(d)) for x in px],px)
                total += 1
    print('Exact-loss example (bits, rounded): original %.6f, pinched %.6f' % (c,z))
    print('Random ensembles checked on joint output matrices:',total)


def achievability():
    # b=2, K=2. The last sector carries a four-dimensional register.
    d,dims = [1,4], [1]*8 + [4]
    V = [np.eye(12)[:,[j,8,9,10,11]] for j in range(8)]
    for w in [.5,.125,.75]:
        t = [w,1-w]
        cp,_,cv,_ = letters(d,dims,t,V,[.125]*8)
        assert abs(cv - (3+t[1]+H(t))) < tol
        assert abs(cp - 3*w) < tol
        # No Weyl averaging on the 4-dimensional output in this example.
    twirled = []
    for x in V:
        for r in range(4):
            for s in range(4):
                y = x.astype(complex)
                y[:,1:] = np.roll(y[:,1:],r,axis=1)*((1j)**(s*np.arange(4)))
                twirled.append(y)
    cp,_,cv,_ = letters(d,dims,[.5,.5],twirled,[1/128]*128)
    assert abs(cp-3.5)<tol and abs(cv-4.5)<tol
    print('K=b=2 checked for 3 laws. Uniform law with Weyl averaging: %.6f and %.6f' % (cp,cv))


def costs():
    count = 0
    for K in (2,3,6,13,37):
        for b in (2,4,16,64,256):
            for i in range(K):
                for h in range(K):
                    lhs = b**(3*(K-1-h))*b**(2*h)*min(b**(2*h),b**(2*i))
                    assert lhs == b**(3*(K-1)+i-abs(h-i))
                    count += 1
            for _ in range(20):
                t = rng.dirichlet(np.full(K*K,.3)).reshape(K,K)
                mismatch = np.arange(K)[None,:]-np.arange(K)[:,None]
                cost = 2*H(t)-H(t.sum(0))-H(t.sum(1))-log2(b)*np.sum(t*abs(mismatch))
                assert cost <= 2*log2((b**.5+1)/(b**.5-1))+tol
    print('Integer sector identities:',count)
    assert Q(9,7)**2 < 2
    print('b=64, uniform law, K=2,16,1024. Guaranteed bits (rounded):')
    print(' '.join('%.6f'%log2(K*49/81) for K in (2,16,1024)))


if __name__ == '__main__':
    probe()
    achievability()
    costs()
