"""Independent finite tests for calibrated pairing inequalities (Python 3)."""
from fractions import Fraction as Q
from math import sin, cos, sqrt, pi
import numpy as np

assert __debug__
def polynomial(v):
    return (2*v*v-v)**2+v*v-1
def single(v):
    return (v**4-Q(1,4))**2+(v*v-Q(1,2))**4-Q(1,16)
for f,a,b in ((polynomial,'0.83260762','0.83260763'),
              (single,'0.83940826','0.83940827')):
    assert f(Q(a))<0<f(Q(b))
    print(f.__name__,'root in',a,b)
d=1/sqrt(2)
def g(z):
    return d*(z+sqrt(max(0,1-z*z)))
def gp(z):
    return d*(1-z/sqrt(1-z*z))
root=.8326076248655038
assert abs(polynomial(root))<2e-14
assert 1-2**(-.25)<1-root
assert (1+d)/2>2**(-.25)>root
print('noise boundary in (1)',round(1-root,9))
I=np.eye(2)
X=np.array([[0.,1],[1,0]])
Z=np.diag([1.,-1])
k=np.kron
def rho(v):
    phi=np.array([1,0,0,1])/sqrt(2)
    return v*np.outer(phi,phi)+(1-v)*np.eye(4)/4
def expect(r,*args):
    u=args[0]
    for a in args[1:]:
        u=k(u,a)
    return np.trace(r@u)
def signs(M,N):
    B=[k(Z,M),k(X,N)]
    projs=[(np.eye(4)+i*B[0])@(np.eye(4)+j*B[1])/4 for i in [-1,1] for j in [-1,1]]
    for p in projs:
        assert np.allclose(p,p.T) and np.allclose(p@p,p) and np.isclose(np.trace(p),1)
    assert np.allclose(sum(projs),np.eye(4))
    return B
def scores(v):
    r=k(rho(v),rho(v))
    wing=[(Z+X)*d,(Z-X)*d]
    link=sum((-1)**(i*j)*expect(rho(v),wing[i],[Z,X][j]) for i in range(2) for j in range(2))/(2*sqrt(2))
    assert abs(link-v)<1e-13
    out=[]
    for j in range(2):
        m=signs(*([X,Z] if j else [Z,X]))
        for l in range(2):
            b=sum((-1)**(l*x+(l^j)*z)*expect(r,wing[x],m[l],wing[z]) for x in range(2) for z in range(2))/4
            out.append(b)
    assert np.max(np.abs(np.array(out)-v*v/2))<1e-13
    return link,sum(out)/2
for v in (0,.5,.8,.832,root,.833,.84,1):
    l,s=scores(v)
    print('visibility, link, swap, violation',("root" if v==root else v),round(l,9),round(s,9),min(l,sqrt(s))>root+1e-10)
count=0
for z in (d,.73,.8,root,.84):
    for i in range(151):
        u=d+(1-d)*i/150
        for j in range(i,151):
            t=d+(1-d)*j/150
            major=g(z)+gp(z)*(u-z)*(t-z)/(1-z)
            assert g(u)*t <= major+2e-14
            count+=1
    assert abs(g(z)*d-(z+sqrt(1-z*z))/2)<2e-14
    A=[g(z)*Z+sqrt(max(0,1-g(z)**2))*X,g(z)*Z-sqrt(max(0,1-g(z)**2))*X]
    assert abs(sum((-1)**(i*j)*expect(rho(1),A[i],[Z,X][j]) for i in range(2) for j in range(2))/(2*sqrt(2))-z)<1e-7
    for P in (Z,X):
        a=expect(k(rho(1),rho(1)),sum(A)/2,k(Z,P),P*d)
        assert abs(a-g(z)*d)<1e-13
print('angle majorant samples',count,'and product saturators OK')
# Arbitrary independent block distributions, arbitrary conditioned local directions.
rng=np.random.default_rng(11630)
for i in range(1000):
    p,q=rng.dirichlet(np.ones(5)),rng.dirichlet(np.ones(6))
    a,b=rng.uniform(0,pi/2,5),rng.uniform(0,pi/2,6)
    c,s,t,h=np.cos(a),np.sin(a),np.cos(b),np.sin(b)
    L,R=d*(p@(c+s)),d*(q@(t+h))
    A=np.outer(c,t)
    B=np.outer(s,h)
    C=np.outer(c,h)
    D=np.outer(s,t)
    w=np.outer(p,q)
    pair=(w*(np.maximum(A,B)+np.maximum(C,D))).sum()/2
    assert pair<=d*g(min(.84,L,R))+1e-13
    r1,r2=rng.random((2,5,6))*pi
    i0=(w*A*np.abs(np.cos(r1)*np.cos(r2))).sum()
    j0=(w*B*np.abs(np.sin(r1)*np.sin(r2))).sum()
    u=max(0,L*L-.5)*max(0,R*R-.5)
    assert 4*i0*j0<=.25+sqrt(max(0,1/16-u*u))+1e-13
print('1000 independent sector mixtures OK')
print('shared-coin separable value',round(min((1+d)/2,sqrt(d)),9),'exceeds independent bound')
print('shared classical one-pairing scores',.5,.5,'violate the calibrated product bound')

# Permanent relay settings: exact threshold brackets, then full outcome tables.
from itertools import product
bits=(-1,1)
def centers(m):
    return list(range(2 if m%3==1 else 1,m,3))
def f(t,k0):
    return t**4+t**(4+2*k0)-1
brackets=['0.84089641','0.86883696','0.88665177']
for j,num in enumerate(brackets):
    assert f(Q(num),j)<0<f(Q(num)+Q(1,10**8),j)
roots=[.8408964152537146,.8688369618327094,.8866517793121622]
def nlabels(b,m):
    return int(b>1)+int(b<m-1)
for m in range(2,501):
    cs=centers(m)
    assert len(cs)==(m+1)//3
    used=set()
    for b in cs:
        used.update(range(max(0,b-2),min(m,b+2)))
    assert used==set(range(m))
print('permanent thresholds within 1e-8 above',*brackets,'and link coverage m=2..500')

def proj(O,h):
    return (I+h*O)/2
def reshape4(O):
    return O.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4)
def device(i,m,cs,ends):
    # Each entry contains a pair of recorded signs and the corresponding effect.
    if i in cs:
        return [((a,h),(np.eye(4)+a*k(Z,Z))@(np.eye(4)+h*k(X,X))/4)
                for a,h in product(bits,repeat=2)]
    for b in cs:
        if abs(i-b)==1:
            t=roots[nlabels(b,m)]**2
            u=sqrt(1-t*t)
            if i in (0,m):
                return [((a,1),proj(t*Z+ends[i]*u*X,a)) for a in bits]
            def joint(h,a):
                A=proj(t*Z+h*u*X,a)
                B=proj(Z,h)
                return k(B,A) if i<b else k(A,B)
            return [((a,h),joint(h,a)) for a,h in product(bits,repeat=2)]
    assert i in (0,m)
    return [((1,h),proj(Z,h)) for h in bits]

def table(m,v):
    cs=centers(m)
    rows={(b,x,y):np.zeros(3) for b in cs for x,y in product(bits,repeat=2)}
    T=reshape4(rho(v))
    for left,right in product(bits,repeat=2):
        ends={0:left,m:right}
        matrix=[]
        for i in range(m+1):
            e=device(i,m,cs,ends)
            assert np.allclose(sum(w for _,w in e),np.eye(len(e[0][1])))
            assert all(np.linalg.eigvalsh(w)[0]>-1e-13 for _,w in e)
            if i==0:
                matrix.append([(s,w.T.flatten()@T) for s,w in e])
            elif i==m:
                matrix.append([(s,w.T.flatten()) for s,w in e])
            else:
                matrix.append([(s,reshape4(w.T)@T) for s,w in e])
        def visit(i,p,z):
            for label,M in matrix[i]:
                t=p@M
                a=z+[label]
                if i<m:
                    visit(i+1,t,a)
                else:
                    assert t>=-1e-13
                    for b in cs:
                        x=left if b==1 else a[b-2][1]
                        y=right if b==m-1 else a[b+2][1]
                        w=a[b-1][0]*a[b+1][0]
                        rows[b,x,y]+=t/4*np.array((1,w*a[b][0],w*a[b][1]))
        for ell,U in matrix[0]:
            visit(1,U,[ell])
    assert all(abs(w[0]-.25)<1e-12 for w in rows.values())
    for b in cs:
        i0=sum(rows[b,x,y][1]/rows[b,x,y][0] for x,y in product(bits,repeat=2))/4
        j0=sum(x*y*rows[b,x,y][2]/rows[b,x,y][0] for x,y in product(bits,repeat=2))/4
        K=nlabels(b,m)
        a=roots[K]**4
        assert abs(i0-v*v*a)<1e-12 and abs(j0-v**(2+K)*(1-a))<1e-12
        val=abs(i0)**(2/3)+abs(j0)**(2/3)
        assert (val>1)==(v>roots[K])
        if K>0 and v==.88:
            assert abs(j0-v*v*(1-a))>.01
for m in range(2,8):
    for v in (.88,.89):
        table(m,v)
    print('raw joint table passed for',m,'links, tested centers',centers(m))

