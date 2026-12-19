"""Independent numerical stress test, without the analytic core derivative tables."""
from itertools import permutations,combinations_with_replacement
import numpy as np
from math import pi,sqrt
rng=np.random.default_rng(735109)
s=sqrt(2)
a=sqrt(6-2*sqrt(6))/6
b=sqrt(6+2*sqrt(6))/6
p=sqrt(6)/9
N=np.eye(7,dtype=complex)
N[:4,:4]=[[-1/3,s/3,-2/3,-s/3],[-s/3,-1/3,s/3,-2/3],
          [s*b,s*a,a,-b],[s*a,-s*b,-b,-a]]
inputs=[(4,5),(0,5),(4,1),(0,1)]
out=[(4,5),(0,5),(1,5),(4,0),(4,1),(0,0),(0,1),(1,1),(4,4),(5,5)]
ids=np.array([[[[7*i+j for i,j in zip(r,src+(2,3,6))] for r in permutations(o+(2,3,6))] for o in out] for src in inputs])
norms=np.array([s if x==y else 1 for x,y in out])
target=np.zeros((4,10))
target[0,0]=target[1,1]=target[2,4]=1
target[3,6]=-1
def amp(M):
    return M.ravel()[ids].prod(axis=3).sum(axis=2)/norms
def jac(M):
    V=M.ravel()[ids]
    J=np.zeros((4,10,49),complex)
    for k in range(5):
        z=np.delete(V,k,axis=3).prod(axis=3)
        np.add.at(J,(np.arange(4)[:,None,None],np.arange(10)[None,:,None],ids[:,:,:,k]),z)
    L=J.reshape((4,10,7,7))/norms[None,:,None,None]
    return np.einsum('ijkl,ka->ijal',L,M)
def evaluate(t):
    R=np.array([[np.cos(t),1j*np.sin(t)],[1j*np.sin(t),np.cos(t)]])
    U=np.eye(7,dtype=complex)
    U[:2,:2]=R
    M=U@N@U.conj().T
    assert np.max(np.abs(amp(M)-p*target))<2e-14
    J=jac(M)
    diffs=[]
    for i,j in combinations_with_replacement(range(7),2):
        diffs.append(1j*(J[:,:,i,j]+J[:,:,j,i])/(1+int(i==j)))
        if i!=j:
            diffs.append(J[:,:,i,j]-J[:,:,j,i])
    B=np.stack(diffs).reshape(49,40)
    sv=np.linalg.svd(np.column_stack([B.real,B.imag]),compute_uv=False)
    assert sv[28]>1.e-4 and sv[29]<1.e-12
    x,y=np.cos(2*t),np.sin(2*t)
    h=s/24
    W=np.array([[1/4+1j*h*x*y,h*x*x-1j*x*y/6],[-h*x*x-1j*x*y/6,1/4-1j*h*x*y]])
    def fn(F):
        H=np.array([[F[1,1],F[2,3]],[F[1,2],F[2,4]]])
        v,u,w=F[3,6],(F[3,5]+F[3,7])/s,(F[3,5]-F[3,7])/s
        Y=np.array([x*v-1j*y*u,x*u-1j*y*v,w])
        return ((5*x*x/12+y*y/4)*F[0,0]+np.trace(W@R.conj().T@H@R)
                +np.array([-x/12,-1j*y/4,-x*h])@Y)
    assert abs(fn(target)-1)<2.e-14
    G=np.array([[fn(J[:,:,i,j]) for i in range(7)] for j in range(7)])/p
    assert np.max(np.abs(G-G.conj().T))<1.e-13
    gap=min(np.linalg.eigvalsh(G))
    assert gap>0.08
    z=rng.normal(size=6)+1j*rng.normal(size=6)
    z/=np.linalg.norm(z)
    X=np.zeros((7,7),complex)
    X[:6,6]=z
    X[6,:6]=-z.conj()
    expected=-p*np.vdot(z,G[:6,:6]@z)
    actual=(fn(amp(M+M@X))+fn(amp(M-M@X)))/2-p
    assert abs(actual-expected)<2.e-14
    return sv[28],sv[29],gap,abs(actual-expected),abs(expected)
if __name__=='__main__':
    vals=np.array([evaluate(t) for t in np.linspace(0,2*pi,65)])
    print('65 angles including both endpoints, all 40 outputs in each test')
    print('unitary derivative rank 29 throughout')
    for label,res in zip(('minimum 29th singular value','maximum 30th singular value',
                          'minimum normal eigenvalue','maximum exchange residual',
                          'minimum error if exchange term dropped'),
                         (vals[:,0].min(),vals[:,1].max(),vals[:,2].min(),vals[:,3].max(),vals[:,4].min())):
        print(label,'%.8g'%res)
