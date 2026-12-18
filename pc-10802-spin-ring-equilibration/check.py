"""Small direct tests, independent of estimates on limiting spectral measures."""
import numpy as np
from math import pi, factorial, comb
from itertools import combinations
from decimal import Decimal as D, localcontext

def direct(n, pot, sector=None):
    labels = list(range(1 << n)) if sector is None else [
        (1 << j) + (1 << k) for j, k in combinations(range(n), 2)]
    lut = {l: i for i, l in enumerate(labels)}
    mat = np.zeros((len(labels), len(labels)))
    for c, l in enumerate(labels):
        for j in range(n):
            if (l >> j) & 1:
                mat[c, c] += sum(v for d, v in enumerate(pot, 1) if (l >> ((j+d)%n)) & 1)
                for k in [(j+1)%n, (j-1)%n]:
                    if (l >> k) & 1 == 0:
                        mat[lut[l ^ (1 << j) ^ (1 << k)], c] += 1
    assert np.array_equal(mat, mat.T)
    return mat, lut

def block(n, k, pot):
    m = n//2
    a = 2*np.cos(pi*k/n)
    diag = np.zeros(m)
    diag[:len(pot)] = pot
    diag[-1] += (-1)**k * a
    r = np.diag(np.ones(m-1), 1)
    return np.diag(diag) + a*(r+r.T)

def check_blocks():
    for n, pot in [(9,[7]),(13,[14,7]),(17,[4,-1,2,0.5])]:
        mat, lut = direct(n, pot, 2)
        m = n//2
        u = np.zeros_like(mat, dtype=complex)
        for k in range(n):
            q = u[:, k*m:(k+1)*m]
            for j in range(n):
                for d in range(1,m+1):
                    row = lut[(1 << j) + (1 << ((j+d)%n))]
                    q[row,d-1] = np.exp(2j*pi*k*(j+d/2)/n)/np.sqrt(n)
            assert np.max(abs(mat @ q - q @ block(n,k,pot))) < 1e-12
        assert np.max(abs(u.conj().T @ u - np.eye(len(mat)))) < 1e-12
    print('Odd-ring blocks including boundary signs OK for N = 9, 13, 17')
    for n, pot in [(6,[7]),(8,[14,7])]:
        mat,_ = direct(n, pot)
        mat -= np.eye(len(mat))*np.trace(mat)/len(mat)
        centered = np.trace(mat @ mat @ mat)/len(mat)
        v = sum(pot)/4
        bound = n*(24*v**3 - 3*pot[0]/8)
        assert centered >= bound > 0
    print('Full centered cubic moment bound OK for N = 6, 8')

def dets(u,z,w):
    a,b = 0,1
    for v in u:
        a,b = b,(z-v)*b-w*a
    return b,a

def prod(u,z,w):
    a,b = dets(u,z,w)
    return a*a-z*a*b+w*b*b

def check_polynomial():
    for b in range(1,13):
        for z in range(-4,5):
            u = [(j%5)-2 for j in range(b)]
            assert sum((-1)**(b-j)*comb(b,j)*prod(u,z,j) for j in range(b+1)) == factorial(b)
        for w in range(12):
            assert prod([14]*(b-1)+[7],7,w) == w**b
    print('Integer forward differences and maximal root multiplicities OK through range 12')
    for u in ([0],[1],[7],[2,3],[-1,1,2],[14,14,7]):
        b = len(u)
        for a in (0.4,1,1.99):
            for q in (0.04,0.6,1.9,3.08):
                z = 2*a*np.cos(q)
                x,y = dets(u,z,a*a)
                d = np.diag(z-np.array(u,dtype=complex))
                for i in range(1,b):
                    d[i,i-1] = d[i-1,i] = -a
                d[-1,-1] -= a*np.exp(-1j*q)
                g = -np.linalg.inv(d)[0,0].imag*2*a*np.sin(q)/pi
                c = (x-a*np.exp(-1j*q)*y)/(2j*a**b*np.sin(q))
                assert abs(g*abs(c)**2*2*pi-1) < 1e-10
    print('Continuum coefficients from boundary resolvent OK including threshold case')

def near_level(b, sign, alter=False):
    with localcontext() as ctx:
        ctx.prec = 82
        v, a, m = D(7), D('0.001'), 2*b+3
        x = v
        for _ in range(25):
            left = D(0)
            for i in range(1,b):
                left = 1/(x-2*v-int(alter and i==b-1)-a*a*left)
            right = 1/(x-sign*a)
            for _ in range(m-b-1):
                right = 1/(x-a*a*right)
            x = v+a*a*(left+right)
        return (x-v)*v**(2*b-1)/a**(2*b)

def packet():
    for b in range(1,7):
        for sign in (-1,1):
            assert abs(near_level(b,sign)-1) < D('0.000002')
            if b > 1:
                assert abs(near_level(b,sign,True)-1) > 10
    print('Dispersion leading term OK through range 6 at a = 0.001 for both end signs')
    print('Changing the last inner coupling defeats cancellation for ranges 2 through 6')
    n = 201
    for b in range(1,5):
        v, t = 7, 151
        coeff, shift = [], []
        for k in range(n//2+1):
            if 2*pi*k/n < pi - 0.85*t**(-1/(2*b)):
                continue
            lam, phi = np.linalg.eigh(block(n,k,[2*v]*(b-1)+[v]))
            idx = np.argmin(abs(lam-v))
            coeff.append(abs(phi[b-1,idx]))
            shift.append(lam[idx]-v)
        j = len(coeff)
        assert j >= 2 and min(coeff) >= 0.5 and max(abs(np.array(shift)))*t <= 0.25
        amp = np.exp(-1j*np.outer(np.linspace(0,t,100),shift)) @ np.array(coeff)/np.sqrt(j*n)
        assert min(abs(amp)) >= np.cos(0.25)*np.sqrt(j/n)/2
    print('Coherent packets pass the endpoint test at N = 201, T = 151, ranges 1 to 4')

if __name__ == '__main__':
    check_blocks()
    check_polynomial()
    packet()
