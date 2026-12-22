"""Independent small-ring checks of PC-13957. Python 3.9+ standard library."""
from math import comb, sqrt, atan, cos, sin
from cmath import exp
from fractions import Fraction

m = 4
L, N = 3*m, 3*m//2
d = 1 << L
weights = [bin(s).count("1") for s in range(d)]
cells = [(i, i+1, i+2) for i in range(0,L,3)]
tri = [(a,b,j,w) for a,b,c in cells for j,w in [(c,4),((c-3)%L,1)]]
def z(s,i):
    return 1-2*((s>>i)&1)
kdiag = [sum(z(s,a)*z(s,b)+z(s,c) for a,b,c in cells) for s in range(d)]
def dot(u,v):
    return sum(x.conjugate()*y for x,y in zip(u,v))
def norm(u):
    return sqrt(dot(u,u).real)
def difference(u,v):
    return [x-y for x,y in zip(u,v)]
def sym(u):
    sums = [0j]*(L+1)
    for x,w in zip(u,weights):
        sums[w] += x
    return [sums[w]/comb(L,w) for w in weights]
def xsite(u,i):
    return [u[s^(1<<i)] for s in range(d)]
def H(u,g,field=1,interaction=1):
    v = [0j]*d
    for s,x in enumerate(u):
        if not x:
            continue
        for a,b,c in cells:
            for i,q in [(a,z(s,b)),(b,z(s,a)),(c,1)]:
                v[s^(1<<i)] += x*(1j*field*z(s,i)+g*q)
        for a,b,c,w in tri:
            if z(s,a)+z(s,b)+z(s,c)==1:
                ids = (a,b,c)
                j = next(j for j,i in enumerate(ids) if z(s,i)==-1)
                for step in (-1,1):
                    y = s^(1<<ids[j])^(1<<ids[(j+step)%3])
                    assert kdiag[y]==kdiag[s]
                    v[y] += 1j*interaction*step*w*x
    return v
def V(u):
    return H(u,1,0,0)

def nullity_check():
    # Generate the constraints from bit flips without the dimer formula.
    seen,piv = {},{}
    for s in range(d):
        f = [Fraction(0)]*(L+1)
        for a,b,c in cells:
            for i,q in [(a,z(s,b)),(b,z(s,a)),(c,1)]:
                f[weights[s^(1<<i)]] += q
        t = difference(f,seen.setdefault(weights[s],f))
        assert not t[0]
        for j in range(1,L+1):
            if t[j]:
                if j not in piv:
                    piv[j] = [x/t[j] for x in t]
                    break
                t = difference(t,[x*t[j] for x in piv[j]])
    assert len(piv)==L
    print('L =',L,'exact rank of old leakage =',len(piv),'of',L+1)

def bell():
    b = [((s>>N)==(s%2**N))*2**(-N/2) for s in range(d)]
    chi = difference(b,sym(b))
    size = norm(chi)
    chi = [x/size for x in chi]
    assert norm(sym(chi)) < 1e-12 and norm(H(chi,0))<1e-11
    assert abs(size**2 - 1 + 2**N/comb(L,N))<1e-11
    k = N+2
    # Expand |+y>^k |-y>^(L-k) in the computational basis.
    amp = []
    for w in range(L+1):
        q = sum(comb(w,r)*comb(L-w,k-r)*1j**r*(-1j)**(w-r)
                for r in range(max(0,k-L+w),min(w,k)+1))
        amp.append(q/sqrt(comb(L,k)*d))
    D = [amp[w] for w in weights]
    assert abs(norm(D)-1)<1e-12
    assert norm(difference(H(D,0),[4*x for x in D]))<1e-11
    got = abs(dot(chi,V(D)))
    expected = 2*m*2**(N/2-2)/((L-1)*size*sqrt(comb(L,k)))
    assert abs(got-expected)<1e-11 and got>0
    print('thermal witness, coupling %.10f, analytic %.10f'%(got,expected))

def orbit(g):
    f = sqrt(1+g*g)
    theta = atan(g)
    psi = [0j]*(d-1)+[1]
    q = H(psi,g)
    assert abs(norm(difference(q,sym(q)))**2-8*g*g*L/9)<1e-10
    # Test conjugacy on an off-orbit vector including active triangles.
    raw = [complex(s%7,s%11)/1000 for s in range(d)]
    def U(u):
        return [x*exp(.5j*theta*k) for x,k in zip(u,kdiag)]
    assert norm(difference(H(U(raw),g),U(H(raw,0,f))))<1e-10
    for t in (0,.29,.89,2.31):
        a,b = -sin(f*t),cos(f*t)
        v = U([a**(L-w)*b**w for w in weights])
        dv = U([f*((w*a**(L-w+1)*b**(w-1) if w else 0)-
                   ((L-w)*a**(L-w-1)*b**(w+1) if w<L else 0))
                for w in weights])
        hv = H(v,g)
        assert norm(difference(hv,[1j*x for x in dv]))<1e-10
        got = .5j*(dot(hv,xsite(v,2))-dot(xsite(v,2),hv))
        assert abs(got+cos(2*f*t))<1e-10
    print('g = %g, conjugacy, leakage, time derivative and commutator OK'%g)
if __name__=='__main__':
    assert __debug__
    nullity_check()
    bell()
    for g in (.03,-.125,.7):
        orbit(g)


# Revision test. Work in the computational basis, independently of the
# total-spin proof. Q removes the full permutation-symmetric subspace.
def local(u, j=0):
    a,b,c=cells[j]
    return [z(s,b)*u[s^(1<<a)] + z(s,a)*u[s^(1<<b)] + u[s^(1<<c)]
            for s in range(d)]

def R(u,j=0):
    a,_,c=cells[j]
    mask=(1<<a)|(1<<c)
    return [(u[s]-u[s^mask])/2 if z(s,a)!=z(s,c) else 0j for s in range(d)]

def Q(u):
    return difference(u,sym(u))

def shift(u):
    return [u[(s>>3)|((s&7)<<(L-3))] for s in range(d)]

def dicke(k):
    amp=[]
    for w in range(L+1):
        amp.append(sum(comb(w,r)*comb(L-w,k-r)*1j**r*(-1j)**(w-r)
                       for r in range(max(0,k-L+w),min(w,k)+1))
                   /sqrt(comb(L,k)*d))
    return [amp[w] for w in weights]

def projected_leakage():
    assert Fraction(5,22)-Fraction(81**2,256**2)>Fraction(1,8)
    assert Fraction(5,22)-Fraction(59*81**2,2048**2)>Fraction(1,8)
    assert abs(norm(R(local([0j]*(d-1)+[1])))**2-2)<1.e-12
    values=[]
    for k in range(L+1):
        E=2*k-L
        D=dicke(k)
        assert abs(norm(D)-1)<1.e-11
        assert norm(difference(H(D,0),[E*x for x in D]))<1.e-10
        u,v=local(D),V(D)
        w=[t/2 for t in difference(xsite(D,2),xsite(D,0))]
        c2=(L*(L-2)+E**2)/(4*L*(L-1))
        assert abs(dot(w,w)-c2)<1.e-10 and norm(sym(w))<1.e-10
        assert abs(dot(w,u)-c2)<1.e-10 and abs(dot(w,v)-c2)<1.e-10
        assert norm(difference(R(w),w))<1.e-10
        assert norm(difference(R(u),R(v)))<1.e-10
        assert norm(R(R(v),1))<1.e-10
        assert norm(difference(shift(Q(v)),Q(v)))<1.e-10
        values.append([c2, norm(R(u))**2, norm(Q(u))**2, norm(Q(v))**2/m])
        assert all(t>=c2-1.e-10 for t in values[-1])
        for vec,radius,div in ((u,256,1),(v,2048,m)):
            b=Q(difference(H(vec,0),[E*x for x in vec]))
            assert (norm(Q(vec))**2-norm(b)**2/radius**2)/div>=.125
    print('L =',L, 'all',L+1,'Y-Dicke levels, minima of witness^2, R, Q-local, Q-total/m')
    print(' '.join('%.10f'%min(v) for v in zip(*values)))
    print('projected energy-moment inequalities and rational constants OK')
if __name__=='__main__':
    projected_leakage()


# Independent local test in the Y basis. Trace out the other L-3 sites
# by summing exact integer multiplicities of each outside configuration.
def local_count(size,k):
    mask=(1,2,4)
    normsq=overlap=normproj=0
    for inside in range(4):
        r=k-inside
        if r<0 or r>size-3:
            continue
        mult=comb(size-3,r)
        a=[0]*8
        b=[0]*8
        # Amplitudes divided by i, all input words have equal weight.
        for s in range(8):
            if bin(s).count('1')!=inside:
                continue
            xa,xb,xc=[1 if s&p else -1 for p in mask]
            a[s^4]+=xc
            a[s^1]-=xa
            b[s^3]+=xa+xb
            b[s^4]+=xc
        for s in range(8):
            sw=(s&2)+((s&1)<<2)+((s&4)>>2)
            normsq+=mult*a[s]**2
            overlap+=mult*2*a[s]*b[s]
            normproj+=mult*(b[s]-b[sw])**2
    expected=Fraction(size*(size-2)+(2*k-size)**2,4*size*(size-1))
    assert normproj>=normsq==overlap
    assert Fraction(normsq,4*comb(size,k))==expected>=Fraction(5,22)
if __name__=='__main__':
    sizes=(12,18,24,60,120,600)
    for size in sizes:
        for k in range(size+1):
            local_count(size,k)
    print('exact local Y-basis tests for all',sum(t+1 for t in sizes),'levels at L =',sizes)
