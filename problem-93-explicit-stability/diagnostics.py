"""Optional numerical diagnostics and negative controls. Run from this directory."""
import itertools
from pathlib import Path
import numpy as np
if not __debug__: raise RuntimeError("Enable assertions")
p=np.sqrt(6)/9
s=np.sqrt(2)
a=np.sqrt(6-2*np.sqrt(6))/6
b=np.sqrt(6+2*np.sqrt(6))/6
U0=np.eye(6)
U0[:4,:4]=[[-1/3,s/3,-2/3,-s/3],[-s/3,-1/3,s/3,-2/3],
           [s*b,s*a,a,-b],[s*a,-s*b,-b,-a]]
outs=list(itertools.combinations_with_replacement((0,1,4,5),2))
def idx(i,j): return outs.index(tuple(sorted((i,j))))
def amp(M):
    # independent direct full permutation sums, no symmetry reduction
    n=len(M)
    extra=(2,3,6) if n==7 else (2,3)
    ps=list(itertools.permutations(range(n-2)))
    col=[g+extra for g in ((4,5),(0,5),(1,4),(0,1))]
    rows=np.array([list(x+extra) for x in outs])
    return (np.prod(M[rows[None,:,None,:],np.array(col)[:,None,np.array(ps)]],axis=-1).sum(-1)/np.array([np.sqrt(2) if i==j else 1. for i,j in outs])).ravel()
T=np.zeros(40,dtype=complex)
for i,pair in enumerate([(4,5),(0,5),(1,4),(0,1)]): T[i*10+idx(*pair)]=1 if i!=3 else -1
def un(n):
    return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
def reduction(M):
    A=M[:6,:6]
    w=M[6:,:6]
    z=M[:6,6:]
    d=M[-1,-1].real
    V=z@w/(2-d)
    B=A+V
    # Df via coefficient extraction at fifth roots.
    J=sum(amp(A+q*V)*q.conjugate()/5 for q in np.exp(2j*np.pi*np.arange(5)/5))
    g=amp(M)
    assert np.linalg.norm(d*amp(A)+(2-d)*J-g)<1.e-12
    assert np.linalg.eigvalsh(np.eye(6)-B.conj().T@B-3*w.conj().T@w/(2-d)**2)[0]>-2.e-13
    assert np.linalg.eigvalsh(np.eye(6)-B@B.conj().T-3*z@z.conj().T/(2-d)**2)[0]>-2.e-13
    return B,g
rng=np.random.default_rng(93103)
for j in range(120):
    M=un(7)@np.diag(np.ones(7) if j%2 else rng.uniform(size=7))@un(7)
    M[-1]*=np.exp(-1j*np.angle(M[-1,-1]))
    reduction(M)
print('120 dense complex tests of both defects and the full permutation identity passed')
for t in np.linspace(-2*np.pi,2*np.pi,19):
    R=np.eye(6,dtype=complex)
    R[:2,:2]=[[np.cos(t),1j*np.sin(t)],[1j*np.sin(t),np.cos(t)]]
    r,c=rng.uniform(size=(2,4))
    c[3]-=r.sum()+c.sum()
    U=np.diag(np.exp(1j*np.r_[r,r[:2]+c[:2]]))@R@U0@R.conj().T@np.diag(np.exp(1j*np.r_[c,0,0]))
    for d in (0,0.5,1221/1229,1.):
        M=np.eye(7,dtype=complex)
        M[:6,:6]=U
        L=M.copy()
        L[6,6]=d
        B,g=reduction(L)
        assert np.linalg.norm(g-d*p*T)<2.e-13
        H=np.eye(7)
        a=(1-d*d)**0.5
        H[2,2]=H[6,6]=d
        H[6,2],H[2,6]=a,-a
        B,g=reduction(M@H)
        assert np.linalg.norm(g-(2*d*d-1)*p*T)<2.e-13
        assert abs(np.linalg.norm(B-U)-3*(1-d)/(2-d))<1.e-13
print('152 exact-family diagnostic cases with phases, bypass, mixed inputs and endpoints passed')

# Mutate a private string in memory only. No changes to the verifier on disk.
code=Path("uniform.py").read_text()
for old,new in [('484*(dk','0*(dk'),('81*(dk','0*(dk'),('16*(dk','0*(dk'),('z-6*I*x*y','z+6*I*x*y')]:
    assert old in code
    env={'__name__':'control'}
    exec(code.replace(old,new,1),env)
    try:
        D,mats=env['node'](20,5)
    except AssertionError:
        assert old[0]=='z'
        print('rejected',old,'identity')
        continue
    assert old[0]!='z'
    data=env['enclose'](D,*mats[4])
    assert not env['positive'](data,72)
    print('rejected',old,'pivot')
