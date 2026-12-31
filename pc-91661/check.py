"""Independent finite diagnostics for the balanced-cut proof, using Python 3.9+."""
from collections import Counter
from itertools import combinations
from math import comb
from random import Random

def sets(k,s):
    for indices in combinations(range(2*k+s),k):
        yield sum(1<<j for j in indices)

def masks(A):
    a = A
    while a:
        yield a
        a = (a-1)&A

def shared(k,s,j):
    return (2**j-1)*(2**(j+s)-1)+(2**(k-j)-1)**2

def gradient_check(k,s):
    # Compare an array multiplication and its differential with marked rectangles.
    d,e = 2**k,2**(k+s)
    L = d*e
    rng = Random(1000+2*k+s)
    z = [rng.choice((1,1j,-1,-1j)) for _ in range(L)]
    H = [rng.randrange(-4,5) for _ in range(L)]
    if L==4:
        z,H = [1,1,1,1j],[1,0,0,0]
    cuts = list(sets(k,s))
    total = [0]*L
    rows = []
    for A in cuts:
        I,J = [0]+list(masks(A)),[0]+list(masks(L-1-A))
        const = d*e*e+d*d*e-d*e
        rect = grad = 0
        g = [0]*L
        for x in range(L):
            for u in I[1:]:
                for v in J[1:]:
                    w = z[x]*z[x^u^v]*(z[x^u]*z[x^v]).conjugate()
                    rect += int(w.real)
                    g[x] += int(w.imag)
            grad += g[x]*H[x]
            total[x] += g[x]
        def gram(h):
            Q = D = 0
            for a in I:
                for b in I:
                    ip = jp = 0
                    for y in J:
                        w = z[a+y]*z[b+y].conjugate()
                        ip += w
                        jp += 1j*w*(h[a+y]-h[b+y])
                    Q += (ip*ip.conjugate()).real
                    D += 2*(ip.conjugate()*jp).real
            return Q,D
        assert gram(H)==(const+rect,-4*grad)
        rows.append((A,g,grad))
    assert any(t for a,g,t in rows)
    # Recompute the derivative for the common direction via the matrix formula.
    for A,g,t in rows:
        I,J = [0]+list(masks(A)),[0]+list(masks(L-1-A))
        assert gram(total)[1]==-4*sum(x*y for x,y in zip(g,total))
    assert sum(sum(x*y for x,y in zip(g,total)) for a,g,t in rows)==sum(x*x for x in total)
    return len(cuts)

def characters(L,A,x):
    # Signed monomials of 2i Im(R). Each has two bit planes for exponents mod four.
    for a in masks(A):
        for b in masks(L-1-A):
            neg = (1<<(x^a))|(1<<(x^b))
            pos = (1<<x)|(1<<(x^a^b))
            yield neg|pos,neg,pos

def spectrum(k,s,j):
    d,e = 2**k,2**(k+s)
    L = d*e
    A = d-1
    B = (1<<j)-1 | (((1<<(k-j))-1)<<k)
    coeff = Counter()
    freq = {r:Counter() for r in (1,2,4)}
    for x in range(L):
        other = list(characters(L,B,x))
        for U,n,p in characters(L,A,x):
            for V,h,l in other:
                # In adding exponent vectors the carry to the high plane is U & V.
                both = U&V
                r = bin(both).count('1')
                assert r in freq
                for H,sign in ((n^h,-1),(p^l,-1),(p^h,1),(n^l,1)):
                    key = (U^V)|((H^both)<<L)
                    coeff[key]+=sign
                    if key:
                        freq[r][key]+=1
    assert coeff.pop(0)==2*L*shared(k,s,j)
    for r,N,J in ((1,4*L*(d-1)**2*(e-1)**2,80),
                  (2,4*L*(d-1)*(e-1)*3*e,48*e),
                  (4,4*L*(d-1)*(e-1),16)):
        assert sum(freq[r].values())<=N
        assert max(freq[r].values(),default=0)<=J
    return d*d*sum(c*c for c in coeff.values())/(4*L*e*e)**2

def overlap(k,s):
    M=comb(2*k+s,k)
    counts=[comb(k,j)*comb(k+s,k-j) for j in range(k+1)]
    assert sum(counts)==M
    S=sum(t*shared(k,s,j) for j,t in enumerate(counts))
    assert S*(k+1)>=(3**k-2**k)**2
    return S

if __name__=='__main__':
    k0=512
    assert 9**k0 >= 8**k0*144*(k0+1)*10**8*k0**4
    assert 9*k0**5>8*(k0+1)**5
    assert (10**4-288)*k0**2 >= 6*10**6
    print("Explicit sufficient-size inequalities passed at k=512.")
    total=0
    for k,s in ((1,0),(1,1),(2,0),(2,1),(3,0),(3,1)):
        total+=gradient_check(k,s)
        if 2*k+s<=6:
            cases=[spectrum(k,s,j) for j in range(k+1)]
            print("k=%d s=%d max d^2 Var(G_AB) over overlaps %.9f"%(k,s,max(cases)))
    for k in range(1,101):
        for s in (0,1):
            overlap(k,s)
    print("Two derivative comparisons on each of",total,"cuts passed.")
    print("Fourier counts passed through 6 qubits. Overlap tests passed for 200 sizes.")
