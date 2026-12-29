"""Independent reconstruction of 9 by 9 matrices. Requires NumPy and SciPy.
These floating-point stress tests supplement the all-weights rational proof.
"""
import numpy as np
def mm(left,right):
    pattern={(1,1):"i,i->",(1,2):"i,ij->j",(2,1):"ij,j->i",(2,2):"ij,jk->ik"}
    return np.einsum(pattern[(left.ndim,right.ndim)],left,right,optimize=False)
from itertools import product,combinations
from scipy.optimize import linprog
if not __debug__:raise SystemExit("Assertions required")
R=range(3)
I=np.arange(3)
omega=np.exp(2j*np.pi/3)
TW=np.array([np.kron(omega**(h*I),omega**(-h*I)) for h in R])
rng=np.random.default_rng(415073)
def ket(v):
    return np.outer(v,v.conj())
def twirl(x,y):
    z=np.kron(x,y)*TW
    return mm(z.T, z.conj()) / 3
def embed(r,A):
    k=3*I+(I+r)%3
    V=np.zeros((9,9),complex)
    V[np.ix_(k,k)]=A
    return V
ID=np.eye(3)
FILL=np.array([embed(r,ID) for r in R])
def trine(r,f):
    result=np.zeros((9,9),complex)
    for powers in product(R,repeat=3):
        y=omega**np.array(powers)
        x=f/y[(I+r)%3]
        result+=twirl(x,y)/27
    return result
def rectangle(r,f,neg,cheap):
    s=(-1)**neg
    a=np.sqrt(.5 if cheap==(r+1)%3 else 2)
    out=np.zeros((9,9),complex)
    for i in R:
        j=(i+1)%3
        x=np.zeros(3,complex)
        y=x.copy()
        x[i]=1
        y[(i+r)%3]=f[i]
        y[(j+r)%3]=a
        x[j]=s*f[j]/a
        out+=twirl(x,y)
    return out

def simultaneous(r,t,f,g,kind):
    # Solve directly in the original row labels. No reduction to rows 1 and 2.
    if kind=='NN': pairs=[(1,1),(1,1),(2,2),(2,2),(1,2),(2,1)]
    elif kind=='PN':pairs=[(0,1),(0,1),(0,2),(0,2),(1,2),(2,1)]
    elif kind=='independent': pairs=list(product((1,2),repeat=2))
    else: raise ValueError(kind)
    phase=np.exp(1j*np.angle(np.prod(f)/np.prod(g))/3)
    out=np.zeros((9,9),complex)
    for k,l in pairs:
        A=f*omega**(k*I)
        B=g*omega**(l*I)*phase
        y=np.ones(3,complex)
        j=0
        for _ in (0,1):
            i=(j-r)%3
            y[(i+t)%3]=y[j]*B[i]/A[i]
            j=(i+t)%3
        x=A/y[(I+r)%3]
        assert abs(x*y[(I+t)%3]-B).max()<2e-14
        out+=twirl(x,y)
    return (2/len(pairs))*out

specs=[]
def build():
    for r in R:
        specs.append(('D',r))
        for j in range(2):
            specs.append(('S',r,j))
            for t in R:
                if r==t:continue
                specs.append(('R',r,j,t))
                if j==0 or r<t:specs.append(('B',r,j,t))
build()
def column(spec):
    k,r,*args=spec
    c=np.zeros(9)
    if k=='D':c[r+6]=1
    else:
        j=args[0]
        c[2*r+j]=1
        if k=='S':c[6:]=1+j
        if k=='R':
            c[6:]=2
            c[6+args[1]]=.5
        if k=='B':
            c[6:]=2
            c[2*args[1]+1]=1
    return c
M=np.stack([column(s) for s in specs],axis=1)
def atom(spec,H):
    k,r,*args=spec
    if k=='D':return FILL[r]
    j=args[0]
    f=H[r,j]
    if k=='S':
        if not j:return trine(r,f)
        return sum(trine(r,f*omega**(i*I)) for i in (1,2))
    t=args[1]
    if k=='R':return rectangle(r,f,j,t)
    if k=='B':return simultaneous(r,t,f,H[t,1],'NN' if j else 'PN')
def solve(weights,phases,check_atoms=False):
    p=np.array(weights).reshape(3,3)
    idx=np.argsort(-p,axis=1)
    a,b,c=np.take_along_axis(p,idx,axis=1).T
    H=np.array([phases[r]*omega**(I*idx[r,j]) for r in R for j in (0,2)]).reshape(3,2,3)
    margin=p.min()*17/114
    goal=np.r_[np.stack([a-b,b-c],axis=1).ravel(),a+b+c-margin]
    out=linprog(np.zeros(len(specs)),A_eq=M,b_eq=goal,method='highs')
    assert out.success and out.x.min()>-1e-10
    A=margin*np.eye(9,dtype=complex)
    for spec,w in zip(specs,out.x):
        if not check_atoms and not w:continue
        prod=atom(spec,H)
        if check_atoms:
            col=column(spec)
            ctrl=sum(col[6+i]*FILL[i]+sum(col[2*i+j]*(-1)**j*embed(i,ket(H[i,j])-ID)
                       for j in range(2)) for i in R)
            assert abs(prod-ctrl).max()<1e-13
        A+=w*prod
    V=np.stack([embed_ket(r,phases[r]*omega**(k*I)) for r in R for k in R])
    target = mm(mm(V.T, np.diag(p.ravel())), V.conj())
    err=abs(A-target).max()/(3*p.sum())
    assert err<2e-13
    return err
def embed_ket(r,v):
    s=np.zeros(9,complex)
    s[3*I+(I+r)%3]=v
    return s
def phases():
    return np.exp(2j*np.pi*rng.random((3,3)))
def stress():
    f,g=phases()[:2]
    bad=simultaneous(1,2,f,g,'independent')
    lit=np.abs(bad[0,4])
    assert abs(lit-.5)<1e-13
    print("Broken NN marginal, third-row residual in doubled construction",round(lit,12))
    seen=0
    for j in range(9):
        for lows in combinations([k for k in range(9) if k!=j],3):
            a=np.full(9,2)
            a[j]=3
            a[list(lows)]=1
            solve(a,phases(),seen<6)
            seen+=1
    assert seen==504
    print(seen,"placements of the original spectrum, all normalized residuals < 2e-13")
    a=[13,13,5,13,13,5,13,5,5]
    row=np.ones((3,3),complex)
    row[1,2]=-1
    solve(a,row,True)
    print("13/5 arrangement: normalized residual < 2e-13")
    a=[1304,1303,1302,1301,1300,504,503,502,501]
    solve(a,row,True)
    print("Simple spectrum outside purity ball: normalized residual < 2e-13")
    b=[3]*6+[1]*3
    c=[29]+[10]*7+[8]
    d=[1]*8+[0]
    trial=[solve(rng.permutation(w),phases()) for w in (a,b,c,d) for _ in range(50)]
    print(len(trial),"additional reconstructions including rank 8, all normalized residuals < 2e-13")
    print("All",len(specs),"product and diagonal generators checked on",8,"phase tables.")
if __name__=='__main__':stress()
