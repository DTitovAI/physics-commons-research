"""PC-90162. Python 3.9+, NumPy. Deterministic finite controls, not a proof."""
import itertools
import numpy as np

def walsh(x):
    a = np.array(x, copy=True)
    n = a.size
    b = 1
    while b < n:
        l, r = a.reshape(-1,2,b).transpose(1,0,2)
        l[:], r[:] = l+r, l-r
        b *= 2
    return a/n

def score(k):
    return (3*5**k + (3**k-6 if k%2 else 2-3**k))//4

def close(x,y):
    assert abs(x-y) < 1e-9*max(1,abs(x),abs(y)), (x,y)

def direct(f,g):
    # Independent Pauli traces, using Q=shift(a) Z(b). Column phases
    # of this basis do not change the squared absolute values.
    n = len(f)
    k = n.bit_length()-1
    x = np.arange(n)
    m = n-1
    U = np.diag(f)+np.diag(g)[::-1]
    assert np.allclose(U @ U.conj().T, np.eye(n))
    wt = np.array([bin(i).count("1") for i in x])
    z = 1-2*(wt[x[:,None]&x]%2)
    S = 0.
    for a,b in itertools.product(x,repeat=2):
        if (a|b) != m:
            continue
        W = (U[:,x^a]*z[b]) @ U.conj().T
        R = W[x[:,None]^x,x] @ z.T/n
        S += np.sum((3.**(k-wt[x[:,None]|x]))*abs(R)**2)
    return S

def transfer(f,g):
    # Evaluate the two possible output flip masks separately.
    n = len(f)
    x = np.arange(n)
    k = n.bit_length()-1
    wt = np.array([bin(i).count("1") for i in x])
    S = 0.
    for a in x:
        for same,other in ((f,g),(g,f)):
            r1 = walsh(same[x^a]*f.conj())
            r2 = walsh(other[::-1][x^a]*g[::-1].conj())
            mask = a if same is f else (n-1)^a
            for b in x[(x|a)==(n-1)]:
                R = r1 + (-1)**int(wt[b])*r2
                S += np.dot(3.**(k-wt[mask|(x^b)]),abs(R)**2)
    return S

def terms(f,g):
    n = len(f)
    k = n.bit_length()-1
    m = n-1
    x = np.arange(n)
    wt = np.array([bin(i).count("1") for i in x])
    w = abs(f)**2-0.5
    u = f*f[::-1]-g*g[::-1]
    assert np.allclose(abs(u),1) and np.allclose(w,w[::-1])
    def interior(h):
        val = 0.
        for a in x:
            d = h[x^a]*h.conj()
            r = abs(walsh(d))**2
            val += 2.**int(wt[a])*np.dot(3.**wt[(m^a)&x]-(-1.)**(k-wt[a]+wt[(m^a)&x]),r)
        return val
    I = interior(f)+interior(g)
    A, B = abs(walsh(w))**2,abs(walsh(w*u))**2
    z = 3.**wt
    rest = 5**k/2+(-1)**k/2 -2*np.dot(z*(5.**(k-wt)+(-1)**k),A)+4*np.dot(z,B)
    coeff = 5.**(k-wt)-z+(-1)**(k-1)*(3.**(k-wt)-z)-2*(k%2)
    lim = coeff[0]/4 + np.dot(coeff,A)
    return I+rest, lim+rest, I, lim

def draw(k,mode,rng):
    n = 2**k
    f,g = np.zeros(n,complex),np.zeros(n,complex)
    for t in range(n//2):
        z = rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        if mode=='generic':
            a,r = np.linalg.qr(z)
            a = a*(np.diag(r)/abs(np.diag(r)))
        else:
            p = (0.5 if mode=='balanced' else rng.choice([0.,1.]))
            a = np.array([[np.sqrt(p),-np.sqrt(1-p)],[np.sqrt(1-p),np.sqrt(p)]])
            a = a*np.exp(1j*rng.random(2)*2*np.pi)
        f[t],g[t],g[~t],f[~t] = a.ravel()
    return f,g

def main():
    rng = np.random.default_rng(90162)
    for k in range(2,11):
        wt = np.array([bin(i).count("1") for i in range(1<<k)])
        cz = (-1.)**(wt*(wt-1)//2)
        cases = [draw(k,m,rng) for m in ['generic','balanced','permutation']]
        cases.append((cz/np.sqrt(2),1j*cz/np.sqrt(2)))
        if k%2==0:
            cases.extend([(cz*(wt%2==j),cz*(wt%2!=j)) for j in [0,1]])
        for j,(f,g) in enumerate(cases):
            s,b,I,L = terms(f,g)
            if k<=4:close(direct(f,g),s)
            close(transfer(f,g),s)
            if k>=5:
                assert I <= L + 1e-7
                assert s <= b+1e-7 and b <= score(k)+1e-7
            if j>=3:close(s,score(k))
        print("k=%d cases=%d direct=%s target=%d OK"%(k,len(cases),k<=4,score(k)))
    for k in range(5,101):
        for t in range(0,k+1,2):
            n=k-t
            c=5**n-3**t+(-1)**(k-1)*(3**n-3**t)-2*(k%2)
            p=c-2*3**t*(5**n+(-1)**k)+4*3**(k-k%2)
            assert (p==0 if t==k else p<0)
    print("Integer coefficients tested for k=5..100.")
if __name__=='__main__':main()
