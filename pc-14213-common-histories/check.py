"""Finite checks for the record and chronological-refinement bounds. Requires NumPy."""
import itertools
import numpy as np
from fractions import Fraction as Q
from math import sqrt,cos,sin,pi

def norm2(x):
    return float(np.vdot(x,x).real)

def gap(rows):
    # Vectorized over every subset of the four chronological cells.
    bits=np.array(list(itertools.product([0,1],repeat=len(rows))))
    return np.max(abs(np.sum(abs(bits@rows)**2,axis=1)-bits@np.sum(abs(rows)**2,axis=1)))

def close(a,b):
    assert abs(a-b) < 3e-12,(a,b)

# The projector onto |s,0> has all-to-all matrix elements 1/m in flag zero.
# Compute the gap using the unitarily equivalent pre-copying branches.
for m in [2,3,5,17,127]:
    p=Q(1,2)
    q=Q(1,m)
    full=m*m*q*q*p
    diagonal=m*q*q*p
    assert full-diagonal==p*(1-q)
    print('all copies touched, m',m,'full',full,'diagonal',diagonal,'gap',full-diagonal)

# Sharp bound. Use integer amplitudes in units 1/(2 sqrt(2) hypot(c,s)).
for c,s in [(1,0),(99,1),(4,3),(1,1),(3,4),(0,1)]:
    u=((c,0,0,s),(0,s,c,0))
    rows=[]
    for v in u:
        for sign in [1,-1]:
            rows.append([v[i]+sign*v[i^1] for i in range(4)])
    denom=8*(c*c+s*s)
    defect=0
    for bits in itertools.product([0,1], repeat=4):
        summed=[sum(b*v[i] for b,v in zip(bits,rows)) for i in range(4)]
        dis=sum(q*q for q in summed)-sum(b*sum(q*q for q in v) for b,v in zip(bits,rows))
        defect=max(defect,abs(dis))
    e=Q(s*s,c*c+s*s)
    assert Q(defect,denom)**2==e*(1-e)
    print('binary, error',e,'max gap',Q(defect,denom),'all 16 subsets')

# Stress the protected two-time bound with complex projectors, arbitrary
# overlaps of the two selected sets of later outcomes, and mixed inputs.
rng=np.random.default_rng(14213)
def haar(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    q,r=np.linalg.qr(a)
    return q*(np.diag(r)/abs(np.diag(r)))
for run in range(100):
    n=8
    u=haar(n)
    p=u[:,:1+run%7]@u[:,:1+run%7].conj().T
    q=np.zeros((n,n),complex)
    for r in [0,4]:
        v=haar(4)[:,:run%5]
        q[r:r+4,r:r+4]=v@v.conj().T
    psi=rng.normal(size=(n,3))+1j*rng.normal(size=(n,3))
    psi/=np.linalg.norm(psi)
    a=p@psi
    b=psi-a
    e=norm2(a[4:])+norm2(b[:4])
    rows=np.array([q@a,a-q@a,q@b,b-q@b]).reshape(4,-1)
    assert gap(rows)**2 <= e*(1-e)+3e-12
print('100 complex mixed two-time inputs passed')

for h in [1,2,8,32,128]:
    m=2*h
    lr=np.kron(np.eye(2),np.ones((h,1))/sqrt(h))
    for theta in [0.0001,pi/6]:
        c,s=cos(theta),sin(theta)
        u=np.eye(m)+lr@(np.array([[c,-s],[s,c]])-np.eye(2))@lr.T
        psi=np.ones(m)/sqrt(m)
        early=u*(u.T@psi)
        e=norm2(early-np.diag(np.diag(early)))
        d=abs(norm2(early[:h])-0.5)
        close(e,1-(1-(1-c)/h)**2)
        close(d,abs(s*c*(1-2*s*s/h)))
        assert d<=2*sqrt((m-1)*e*(1-e))+(m-2)*e+1e-12
        if theta<0.001: assert abs(d/sqrt(m*e)-1/sqrt(2)) < 1e-6
    print('many labels, m',m,'e %.8f gap %.8f'%(e,d))

# Four interleaved binary times A1, B1, A2, B2. Final registers
# A1 A2 A1' A2' B1 B2 B1' B2' control. At B1 and B2 use different
# protected copies of A. On control one the two B events respectively
# use X on A1 and A1'. Thus no one full copy avoids both events.
idx=np.arange(512)
bit=lambda i: (idx>>i)&1
def event(k,t,a):
    if k==0 or k==2: return a*(bit(k//2)==t)
    x=0 if k==1 else 2
    ideal=a*(bit(4+k//2)==t)
    other=(a+(-1)**t*a[idx^(1<<x)])/2
    return np.where(bit(8)==1,other,ideal)
def read(who,label,copy=0):
    out=np.ones(len(idx),bool)
    for j,x in enumerate(label): out &= (bit(4*who+2*copy+j)==x)
    return out
def branches(steps,psi):
    rows={():psi}
    for k in steps: rows={a+(b,):event(k,b,v) for a,v in rows.items() for b in (0,1)}
    return rows
for control in [0,1e-6,0.01]:
    psi=np.zeros(len(idx),complex)
    for i in range(4):
        for j in range(4):
            x=i*5+j*80
            psi[x]=sqrt(1-control)/4
            psi[x+256]=sqrt(control)/4
    close(norm2(psi),1)
    de={}
    for who in (0,1):
        steps=(who,who+2)
        rows=branches(steps,psi)
        err=sum(norm2(v*(~read(who,k))) for k,v in rows.items())
        for count in range(3):
            short=branches(steps[:count],psi)
            de[who,count]=sqrt(sum(norm2(v-psi*read(who,k)) for k,v in short.items()))
            assert de[who,count]**2<=4*err+1e-12
    for step,copy in [(1,1),(3,0)]:
        for a in itertools.product([0,1],repeat=(step+1)//2):
            mask=read(0,a,copy)
            probe=np.exp(1j*idx)
            close(norm2(event(step,0,probe*mask)-mask*event(step,0,probe)),0)
            mask=read(0,a,1-copy)
            assert norm2(event(step,0,probe*mask)-mask*event(step,0,probe))>0.01
        # Both copies agree on the original state, so the switching cost is zero.
        close(norm2(psi*(bit(0)!=bit(2))),0)
        close(norm2(psi*(bit(1)!=bit(3))),0)
    merged=branches(range(4),psi)
    v=np.array(list(merged.values()))
    w=np.array([psi*read(0,k[::2])*read(1,k[1::2]) for k in merged])
    d=sum(de[j,l]+de[j,l+1] for j in range(2) for l in range(2))
    dist=np.linalg.norm(v-w)
    gram=v.conj()@v.T
    diff=gram-w.conj()@w.T
    tr=sum(abs(np.linalg.eigvalsh(diff)))
    assert dist<=d+1e-12 and tr<=2*d+1e-12
    # All subsets, computed in batches using the Gram matrix.
    off=(gram-np.diag(np.diag(gram))).real
    delta=0
    for start in range(0,1<<16,1024):
        a=(np.arange(start,start+1024)[:,None]>>np.arange(16))&1
        delta=max(delta,np.max(abs(np.sum((a@off)*a,axis=1))))
    assert delta<=2*sqrt(15)*d+14*d*d+1e-12
    if control==0: close(d,0)
    print('switching, control %.6g D %.7g distance %.7g Gram error %.7g coarse max %.7g'%
          (control,d,dist,tr,delta))

# Lift a primal optimizer at m=4 to actual branches. Integers scaled
# by 2 sqrt(24). Each permutation is a different later sector.
m=4
perms=list(itertools.permutations(range(m)))
u=np.zeros((len(perms),m),int)
for n,p in enumerate(perms):
    u[n,list(p)]=[1,1,1,-1]
assert np.array_equal(u.T@u,24*np.eye(m,dtype=int))
assert np.all(u.sum(axis=1)==2)
for i in range(4):
    err=sum(u[n,i]**2 for n,p in enumerate(perms) if p[0]!=i)
    assert err==18
disc=sum(sum(v[list(p[:3])])**2-sum(v[list(p[:3])]**2) for v,p in zip(u,perms))
assert Q(int(disc),96)==Q(3,2)

# Verify every principal minor of both scaled dual certificates.
def det(M):
    if M.shape[0]==0: return 1
    return sum((-1)**j*int(M[0,j])*det(np.delete(M[1:],j,axis=1))
               for j in range(M.shape[1]))
for bits in itertools.product([0,1],repeat=4):
    G=np.outer(bits,bits)-np.diag(bits)
    I=np.eye(4,dtype=int)
    for W in [2*I+np.ones((4,4),int)-2*G,I+G]:
        for size in range(5):
            for ix in itertools.combinations(range(4),size):
                assert det(W[np.ix_(ix,ix)])>=0
print('m=4 exact lift, 24 sectors, individual error 3/4, maximum absolute gap 3/2')
print('512 exact dual minor tests passed')
# Check the compressed spectrum against the full matrix for all types.
for m in range(2,16):
    for sign,k,first in itertools.product([1,-1],range(m),[0,1]):
        a,b,c=rng.normal(size=3)
        cols=np.eye(m)
        v=np.zeros(m)
        v[0]=first
        v[1:k+1]=1
        G=np.outer(v,v)-np.diag(v)
        U=a*cols+b*np.ones((m,m))+c*np.diag(cols[0])-sign*G
        basis=[cols[0]]
        other=[]
        for group,value in [(cols[1:k+1],a+sign),(cols[k+1:],a)]:
            if len(group):
                basis.append(group.sum(axis=0)/sqrt(len(group)))
                other.extend([value]*(len(group)-1))
        mat=np.array(basis)
        vals=list(np.linalg.eigvalsh(mat@U@mat.T))+other
        close(max(abs(np.linalg.eigvalsh(U)-sorted(vals))),0)
print('dual block spectra agree at every type for m=2 through 15')
print('all checks passed')
