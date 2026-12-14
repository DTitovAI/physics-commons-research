"""Small geometric and power audits. Requires NumPy. No PDE solver."""
import math
from fractions import Fraction
import numpy as np
from numpy.linalg import norm
if not __debug__:raise SystemExit("Enable assertions")

def wave(k):
    z=np.array([0.,0.,1.])
    x=np.cross(z,k)
    x/=norm(x)
    return (x+1j*np.cross(k/norm(k),x))/math.sqrt(2)

def split(k,f,t):
    b=norm(k)
    mu=k[2]/b
    h=math.sqrt(1-mu*mu)
    ex=k.copy()
    ex[2]=0
    ex/=norm(ex)
    ez=np.array([0.,0.,1.])
    ey=np.cross(ez,ex)
    al=1-(1-f)*t
    be=1+f*t
    x=((1+al*al-be*be)/2-al*f*mu*mu)/h
    z=al*f*mu
    y=math.sqrt(al*al-z*z-x*x)
    a=b*(x*ex+y*ey+z*ez)
    c=k-a
    assert abs(norm(c)-b*be)<1.e-12
    assert abs(a[2]/norm(a)-mu*f)+abs(c[2]/norm(c)-mu*(1-f))<1.e-12
    G=wave(k).conj()@np.cross(wave(a),wave(c))
    assert abs(abs(G)-(1+al+be)*norm(np.cross(a,c))/(math.sqrt(8)*norm(a)*norm(c)))<1e-12
    return a,c,al,be,G

def example(depth=6):
    rng=np.random.default_rng(4130)
    v=[np.array([1599.,0,80])/1601]
    p=[1.]
    U=[1.]
    A=[1.+0j]
    triangles=[]
    # Full to depth six, no clipping. All leaves enter the balance audit.
    for n in range(2**depth-1):
        f=rng.uniform(.55,.60)
        t=rng.uniform(.70,.80)
        a,c,al,be,G=split(v[n],f,t)
        d=(al*be/(f*(1-f)))**(1/6)/math.sqrt(2*t*abs(G)*U[n])
        triangles.append((n,len(v),len(v)+1))
        for k,r,phase in [(a,f,1.),(c,1-f,-A[n]*G.conjugate()/abs(A[n]*G))]:
            v.append(k)
            p.append(p[n]*r)
            U.append(d)
            A.append(d*(p[-1]/norm(k))**(1/3)*phase)
    v,p,A=map(np.array,(v,p,A))
    N=len(v)
    V=np.vstack((v,-v))
    X=np.array([wave(k)*a for k,a in zip(v,A)])
    assert norm(np.cross(v,X)*1j-norm(v,axis=1)[:,None]*X)<1e-12
    X=np.vstack((X,X.conj()))
    w=V[:,2]/norm(V,axis=1)
    # Sum all pairs, and find every unintended detuning in both helicities.
    a,b=np.triu_indices(2*N,1)
    sel=b!=a+N
    a,b=a[sel],b[sel]
    out=V[a]+V[b]
    freq=out[:,2]/norm(out,axis=1)
    det=w[a]+w[b]
    same=abs(det-freq)
    other=abs(det+freq)
    intended=set()
    for i,j,k in triangles:
        for u,r,t in [(j,k,i),(i,k+N,j),(i,j+N,k)]:
            intended.add((min(u,r),max(u,r),t))
            u,r,t=((o+N)%(2*N) for o in (u,r,t))
            intended.add((min(u,r),max(u,r),t))
    mask=np.ones(len(a),bool)
    actual=set()
    B=np.zeros_like(X)
    for i in range(2*N):
        hit=np.nonzero(norm(out-V[i],axis=1)<1.e-10)[0]
        for h in hit:
            j,k=a[h],b[h]
            actual.add((j,k,i))
            assert same[h]<1.e-12
            mask[h]=False
            # Use projected physical advection, independently of helical coefficients.
            Y=-1j*((X[j]@V[k])*X[k]+(X[k]@V[j])*X[j])
            Y-=V[i]*(V[i]@Y)/(V[i]@V[i])
            B[i]+=Y
    assert actual==intended
    gap=min(min(same[mask]),min(other))
    assert gap>1.e-10
    target=np.zeros(N)
    target[0]=-1
    target[len(triangles):]=p[len(triangles):]
    P=2*np.sum(X[:N].conj()*B[:N],axis=1)
    err=max(abs(P-target))
    assert err<1.e-12
    assert abs(sum(P))<1e-12 and abs(norm(v,axis=1)@P)<1.e-12
    print("carriers, triangles, signed unordered resonant pairs",N,len(triangles),len(actual))
    print(f"smallest unintended gap {gap:.9g}, maximum complex power error {err:.3g}")
    # Rounding preserves all intended sums. Use the exact rational unit root.
    for L in [1601*10**4,1601*10**7]:
        W=np.rint(v*L).astype(np.int64)
        W[-1]=W[0]-np.sum(W[len(triangles):-1],axis=0)
        for i,j,k in reversed(triangles):W[i]=W[j]+W[k]
        assert np.array_equal(W[0],np.rint(v[0]*L).astype(np.int64))
        assert min(W[:,2])>0
        ff=W[:,2]/norm(W,axis=1)
        miss=max(abs(ff[i]-ff[j]-ff[k]) for i,j,k in triangles)
        print(f"lattice L={L}, maximum frequency mismatch {miss:.6g}")

def walk(m,steps):
    # Exact integer weights. This is a scalar transport check, no geometry.
    # alpha=20/29, beta=29/20, f=29/49.
    v={0:1}
    for _ in range(steps):
        u={}
        for n,a in v.items():
            if abs(n)==m:
                u[n]=u.get(n,0)+49*a
            else:
                u[n-1]=u.get(n-1,0)+29*a
                u[n+1]=u.get(n+1,0)+20*a
        v=u
    p=49**steps
    assert sum(v.values())==p
    assert sum(w*29**(n+m)*20**(m-n) for n,w in v.items())==p*29**m*20**m
    low,high=v[-m],v[m]
    res=p-low-high
    assert 0<res*10**9<p
    q=Fraction(29,20)**m
    assert Fraction(low,p)<q/(q+1)<Fraction(low+res,p)
    print(f"exit ratio {float(q):.6g}, depth {steps}, low {low/p:.12g}, high {high/p:.12g}, unfinished {res/p:.3g}")

if __name__=="__main__":
    example()
    walk(12,1600)
    walk(20,2200)
