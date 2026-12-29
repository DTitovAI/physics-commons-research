"""Exact scope and APPT checks, followed by floating-point product reconstructions."""
from itertools import product
from fractions import Fraction as F
import numpy as np
if not __debug__:raise RuntimeError("Assertions required")

def hildebrand(p):
    # The two matrices in Eq. (5) for 3 x 3. Check all principal minors.
    a,b,c,d,e,f,g,h,i=sorted(p,reverse=True)
    assert i>0
    out=[]
    for u,v in [(g,f),(f,g)]:
        x,y,z=2*i,2*u,2*d
        t,m,n=h-a,v-b,e-c
        det=x*y*z+2*t*m*n-x*n*n-y*m*m-z*t*t
        out.append((x,x*y-t*t,det))
        assert min(*out[-1],y,z,x*z-m*m,y*z-n*n)>=0
    print('APPT',sorted(p,reverse=True),out)
    return out

def exact():
    p=[13,9,5]*3
    assert 12**2+16**2==(5*4)**2
    assert hildebrand(p)==[(10,36,72),(10,116,264)]
    assert 8*sum(x*x for x in p)-sum(p)**2==39
    # At distance delta or less from a state with an ME eigenbasis.
    delta=F(17,342*9)
    assert F(4,81)>delta and (F(4,81)-delta)**2>3*delta**2
    assert 3*delta**2 < F(12,81)**2 and delta>F(1,300)
    assert hildebrand([9,9,3]*3)==[(6,0,0),(6,72,648)]
    assert 7-4*2<0
    # Scattered triples, in row-major numbering.
    assert 20**2+21**2==29**2
    d=[38,66,56]
    r=[29,0,18]
    p=[x+s*t for x,t in zip(d,r) for s in (-1,0,1)]
    assert hildebrand(p)==[(18,72,308),(18,720,848)]
    K=[[0]*9 for _ in range(9)]
    for a,cells in zip(d,[(0,1,5),(6,7,8),(2,3,4)]):
        for j in cells:K[j][j]=a
    for j,k,w in [(0,1,20),(0,5,21),(2,4,18)]:
        K[j][k]=K[k][j]=-w
        if j//3!=k//3 and j%3!=k%3:
            b,c=3*(j//3)+k%3,3*(k//3)+j%3
            assert K[b][c]==0
            K[b][c]=K[c][b]=-w
    q=sum(K[i][j] for i,j in product((0,1,5),repeat=2))
    assert q==114-118==-4
    print('Scattered comparison test',q)
    print('Scope controls OK')

omega=np.exp(2j*np.pi/3)
offset=np.array([(j-i)%3 for i,j in product(range(3),repeat=2)])
def cell(i,r):return 3*i+(i+r)%3
def trial(centres,d,z):
    r=np.linalg.norm(z,axis=1)
    p=sorted(np.r_[d,d+r,d-r],reverse=True)
    assert min(p)>=0 and np.dot(p,[-3,0,0,0,0,0,1,3,9])>=0
    assert np.dot(p,[-6,-3,-2,1,2,3,4,6,9])>=0
    R=np.diag(d[offset]).astype(complex)
    eps=sum(p)/300
    K=np.diag(d[offset]-eps)
    links=[]
    for s,i in enumerate(centres):
        A=cell(i,s)
        for k in (0,1):
            j=(i+k+1)%3
            B=cell(j,s)
            C,D=3*i+B%3,3*j+A%3
            val=z[s,k]
            if val==0:continue
            R[A,B],R[B,A]=val,val.conjugate()
            for a,b in [(A,B),(C,D)]:
                K[a,b]-=abs(val)
                K[b,a]-=abs(val)
            links.append((A,B,C,D,val))
    assert np.max(abs(np.linalg.eigvalsh(R)[::-1]-p))<1.e-10
    y=np.linalg.solve(K,np.ones(9))
    assert y.min()>0
    M=np.zeros_like(R)
    for A,B,C,D,val in links:
        a=np.sqrt(abs(val)*y[B]/y[A])
        b=np.sqrt(abs(val)*y[D]/y[C])
        h=np.conj(val)/a
        # Build the entire two-factor product from the local vectors.
        u,v=np.zeros(3,complex),np.zeros(3,complex)
        u[A//3],u[B//3]=1,h/b
        v[A%3],v[B%3]=a,b
        for k in range(3):
            g=omega**(k*np.arange(3))
            f=np.kron(g*u,g.conj()*v)
            M+=np.outer(f,f.conj())/3
    target=R-eps*np.eye(9)
    fill=(target-M).diagonal().real
    assert fill.min()>0 and np.max(abs(fill-1/y))<1.e-10
    assert np.max(abs(M+np.diag(fill)-target))<1.e-10
    return R

def examples():
    d=np.full(3,9.)
    z=np.array([(12/5,(16/5)*omega**s) for s in range(3)])
    R=trial([0,0,0],d,z)
    eig,U=np.linalg.eigh(R)
    assert np.max(abs(U[:3,3:6]))<1.e-10
    X=np.roll(np.eye(3),1,axis=0)
    Y=X@X@np.diag(omega**(-np.arange(3)))
    assert np.max(abs(X@Y-omega*Y@X))<1.e-10
    rng=np.random.default_rng(170)
    for centres in product(range(3),repeat=3):
        trial(centres,d,z)
        for _ in range(10):
            a=rng.uniform(0,np.pi/2,3)
            z1=rng.uniform(0,3.5,(3,1))*np.column_stack((np.cos(a),np.sin(a)))
            phases=np.exp(2j*np.pi*rng.random((3,2)))
            trial(centres,d+rng.uniform(-.25,.25,3),z1*phases)
    trial([0,1,2],d,np.array([[4.,0],[0,0],[0,4.]]))
    print('All 27 centres, 270 heterogeneous trials, worked example and zero-edge control OK')
if __name__=='__main__':
    exact()
    examples()
