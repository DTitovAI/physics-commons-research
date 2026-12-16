"""Independent continuous proof for the submitted union. Run without -O."""
from pathlib import Path
from math import comb, factorial
from fractions import Fraction as F
import hashlib, json
import numpy as np
from flint import arb as R, acb as C, acb_mat as Mat, ctx

if not __debug__:
    raise RuntimeError('Assertions are required.')
ctx.prec = 175
pi = R.pi()
ii = C(0,1)
B = 26873120
dims = (18,18,10)
scale = 2**30
root = Path(__file__).resolve().parent
source = root/'submission/aperture.json'

def geometry():
    body = source.read_bytes()
    print('aperture SHA256', hashlib.sha256(body).hexdigest(), flush=True)
    assert len(body) <= 2**20
    data = json.loads(body)
    assert data['version']==2 and data['kind']=='rectangles'
    assert set(data)=={'version','kind','rectangles'}
    rows = data['rectangles']
    assert all(len(r)==4 and all(type(t) is int for t in r) for r in rows)
    rect={tuple(r) for r in rows}
    assert len(rect)==len(rows)==46656
    assert all(l<h and b<t and max(l*l,h*h)+max(b*b,t*t)<=B for l,h,b,t in rect)
    assert rect=={(-h,-l,b,t) for l,h,b,t in rect}=={(l,h,-t,-b) for l,h,b,t in rect}
    assert sum((h-l)*(t-b) for l,h,b,t in rect)==B
    assert all(l*h>=0 and b*t>=0 for l,h,b,t in rect)
    pos=[(l,h,b,t) for l,h,b,t in rect if l>=0 and b>=0]
    assert 4*len(pos)==len(rows)
    X=sorted({(l,h) for l,h,b,t in pos})
    Y=sorted({(b,t) for l,h,b,t in pos})
    for axis in X,Y:
        assert all(z[1]<=w[0] for z,w in zip(axis,axis[1:]))
    print('rectangles',len(rows),'area',B,'positive intervals',len(X),len(Y))
    return X,Y,sorted((X.index((l,h)),Y.index((b,t))) for l,h,b,t in pos)

def spatial(k,X,Y,cells):
    n=2*k
    b=sum(F(140**(n-2*j)*60**j,factorial(n-2*j)*factorial(j)) for j in range(k+1))
    w=[(X[i][1]-X[i][0],Y[j][1]-Y[j][0]) for i,j in cells]
    weighted=4*sum(x*y*(x**n+y**n) for x,y in w)
    return 20*b*F(factorial(k)**4*weighted,(n+1)*factorial(n)**2*B**(k+1))

def budget(area):
    space=spatial(3,*area)
    assert space<F(4,10**6)
    n,m,l=dims
    def err(deg,half):
        return 2*half**deg/factorial(deg)
    interp=(20+n)*err(n,F(15,8))+(2*n-1)*20*err(m,F(9,4))+(2*n-1)*(2*m-1)*20*err(l,F(1,4))
    assert interp<F(1,10**6)
    assert space+interp<F(5,10**6)
    print('Gauss, interpolation errors < 0.000004, 0.000001')
    assert 4*F(7**35,factorial(35)**2)+2*1100*F(1,4**29*factorial(29))<F(1,10**35)
    assert sum(F(7**i,factorial(i)**2) for i in range(35))<1100

def grid(n):
    return [((R(2*i+1)/(2*n)).cos_pi()+1)/2 for i in range(n)]

def inverse(t):
    n=len(t)
    B=Mat(n,n,[comb(n-1,k)*v**k*(1-v)**(n-1-k) for v in t for k in range(n)])
    return B.inv()

def receiver(z):
    a = [((ii*z/288)**m)/factorial(m) for m in range(29)]
    b = -z*z/576
    return [b**j/factorial(j)**2 * sum(a[m]/(1+m+j) for m in range(29)) for j in range(35)]

def kernel(z,r2,c):
    h=c[-1]
    for v in c[-2::-1]:
        h=h*r2+v
    return (ii*z*(r2-R(3)/5)).exp()*(h+C(R(0,'1e-35'),R(0,'1e-35')))

def coefficients(squares):
    nz,nx,ny=dims
    tz,tx,ty=map(grid,dims)
    Z,X,Y=map(inverse,(tz,tx,ty))
    start=2*pi*360000*9/(345*1330)
    assert start>44 and start*11/9<55 and start/9<5
    xparts,yparts,cells=squares
    def axis(parts):
        nodes=[];wt=[]
        unit=1/R(B).sqrt()
        for a,b in parts:
            for v,w in [(-1,5),(0,8),(1,5)]:
                nodes.append((a+(b-a)*(1+v*(R(3)/5).sqrt())/2)*unit)
                wt.append(w*(b-a)*unit/18)
        return nodes,wt,[x*x for x in nodes]
    x,wx,x2=axis(xparts)
    y,wy,y2=axis(yparts)
    tab=Mat(nz,nx*ny)
    for k,t in enumerate(tz):
        z=start*(1+2*t/9)
        c=receiver(z)
        V=Mat(len(x),len(y))
        for a,b in cells:
            for i in range(3*a,3*a+3):
                for j in range(3*b,3*b+3):
                    V[i,j]=4*wx[i]*wy[j]*kernel(z,x2[i]+y2[j],c)
        L=Mat(nx,len(x),[(z*s*3*u/20).cos() for s in tx for u in x])
        H=Mat(len(y),ny,[(z*s*u/60).cos() for u in y for s in ty])
        M=X*(L*(V*H))*Y.transpose()
        for a in range(nx):
            for b in range(ny):
                tab[k,a*ny+b]=M[a,b]*z/pi
        if k%4==0:print('slab',k+1,flush=True)
    M=Z*tab
    nums=[]
    for i in range(nz):
        for j in range(nx*ny):
            z=M[i,j]*scale
            pair=[]
            for t in [z.real,z.imag]:
                v=int(float(t.mid()))
                assert abs(v)<2**43 and abs(t-v)<2
                pair.append(v)
            nums.append(pair)
    return np.array(nums,dtype=np.int64).reshape(dims+(2,))

def halves(b,axis):
    x=np.moveaxis(b,axis,0).copy()
    l=np.empty_like(x)
    r=np.empty_like(x)
    for i in range(len(x)):
        l[i]=x[0]
        r[-1-i]=x[-1]
        x=(x[1:]+x[:-1])>>1
    return np.moveaxis(l,0,axis), np.moveaxis(r,0,axis)

def denom(index,level):
    zlo=2*F(314159,100000)*360000*9/(345*1330)
    h2=(zlo*(1+F(2*index,9*2**level))/1152)**2
    return 1-h2/6+h2*h2/120

def certify(b,target,flat=False):
    # Round each subdivision towards minus infinity. Project the full control hull.
    assert b.dtype==np.int64 and np.max(abs(b))<2**43
    assert target>0
    stack=[(b,(0,0,0),2,0)]
    leaves=0
    deepest=0
    while stack:
        c,depth,e,iz=stack.pop()
        p,q=map(int,c[tuple(v//2 for v in dims)])
        shift=max(0,max(abs(p),abs(q)).bit_length()-17)
        p,q=p>>shift,q>>shift
        assert abs(p)<=2**17 and abs(q)<=2**17
        v=int((p*c[...,0]+q*c[...,1]).min())-(abs(p)+abs(q))*e
        d=F(1) if flat else denom(iz,depth[0])
        required=target*d**2+2*F(3)*F(5,10**6)+F(5,10**6)**2
        if v>0 and v*v*required.denominator>required.numerator*scale**2*(p*p+q*q):
            leaves+=1
            deepest=max(deepest,sum(depth))
            continue
        if sum(depth)>47:
            raise ArithmeticError('insufficient margin')
        axis=min(range(3),key=lambda k:depth[k]+(3 if k==2 else 0))
        new=tuple(v+(k==axis) for k,v in enumerate(depth))
        for side,h in enumerate(halves(c,axis)):
            stack.append((h,new,e+dims[axis]-1,2*iz+side if axis==0 else iz))
    print('leaves',leaves,'maximum depth',deepest,'flat denominator bound',flat,
          'power >',str(target), flush=True)
    return target

if __name__=='__main__':
    area=geometry()
    budget(area)
    b=coefficients(area)
    assert certify(b,F(5555,1000),True)>F(5484789,10**6)
    assert certify(b,F(556006,100000))>F(5559267,10**6)
