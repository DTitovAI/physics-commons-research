"""Integer interval verification of the local fan isolation. No packages."""
import math
from pathlib import Path

D = 10**15
class I:
    def __init__(self, a, b=None):
        self.a = a
        self.b = a if b is None else b
        assert type(a) is int and type(self.b) is int and a <= self.b
    def __neg__(x): return I(-x.b,-x.a)
    def __add__(x,y):
        if type(y) is int: return I(x.a+D*y,x.b+D*y)
        return I(x.a+y.a,x.b+y.b)
    __radd__ = __add__
    def __sub__(x,y): return x+(-y)
    def __rsub__(x,y): return (-x)+y
    def __mul__(x,y):
        if type(y) is int: return I(x.a*y,x.b*y) if y>=0 else I(x.b*y,x.a*y)
        p=(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b)
        return I(min(p)//D,-(-max(p)//D))
    __rmul__ = __mul__
    def __truediv__(x,y):
        if type(y) is int:
            assert y>0
            return I(x.a//y,-(-x.b//y))
        return x*y.inv()
    def inv(x):
        if x.b<0:return -(-x).inv()
        assert x.a>0
        return I(D*D//x.b,-(-D*D//x.a))
    def __rtruediv__(x,y): return y*x.inv()
    def __pow__(x,n):
        if n==2:
            a,b=x.a*x.a,x.b*x.b
            return I(0 if x.a<=0<=x.b else min(a,b)//D,-(-max(a,b)//D))
        assert n>0
        return (x**(n-1))*x
    def sqrt(x):
        assert x.b>=0
        return I(math.isqrt(D*max(0,x.a)),math.isqrt(D*x.b)+1)
    def up(x): return I(x.b)
    def mag(x): return I(max(-x.a,x.b))
    def __repr__(x): return '[%.6g,%.6g]'%(x.a/D,x.b/D)

centers={
3: [341734697, 316530605, 341734697, -698138922, 0, 698138922, -1172695380, -334938052, 334938052, 1172695380, 511444267] ,
4: [260162337, 239837663, 239837663, 260162337, -813161472, -253143377, 253143377, 813161472, -1206378325, -519581067, 0, 519581067, 1206378325, 703765413] ,
5: [210065373, 194171818, 191525618, 194171818, 210065373, -890283665, -414840500, 0, 414840500, 890283665, -1229818774, -640412105, -205221255, 205221255, 640412105, 1229818774, 865656049] ,
6: [176113628, 163383481, 160502891, 160502891, 163383481, 176113628, -946363718, -529363323, -172066378, 172066378, 529363323, 946363718, -1247325117, -726988525, -348000560, 0, 348000560, 726988525, 1247325117, 1005129237] ,
}

O=I(D)
zero=I(0)
def simplelog(x):
    assert D<=x.a<=x.b<=2*D
    z=(x-1)/(x+1)
    v=z
    s=z
    for i in range(3,37,2):
        v=v*z*z
        s=s+v/i
    return 2*s+I(0,1)
def scalar(t):
    assert t>0
    k=0
    while t<D:
        t*=2;k-=1
    while t>=2*D:
        t=(t+1)//2;k+=1
    # Only used on integer-grid endpoints. Allow for upward rounding in halving.
    return k*simplelog(2*O)+simplelog(I(t))+I(-2,0)
def logabs(x):
    if x.b<0:return logabs(-x)
    return I(scalar(x.a).a,scalar(x.b).b)

def system(n,X):
    d,b,c,l=X[:n],X[n:2*n],X[2*n:-1],X[-1]
    size=len(X)
    F=[];J=[]
    for i,u in enumerate(b+c):
        row=[zero]*size
        row[n+i]=O
        val=u
        for j,z in enumerate(b):
            if j==i:continue
            gap=u-z
            val-=d[j]/gap
            row[j]=-1/gap
            q=d[j]/gap**2
            row[n+i]+=q
            row[n+j]-=q
        F.append(val);J.append(row)
    for i,z in enumerate(b):
        val=logabs(d[i])+l
        row=[zero]*size
        row[i]=1/d[i];row[-1]=O
        for k,u in enumerate(c):
            A=1/(O+sum(w/(u-v)**2 for w,v in zip(d,b)))
            L=logabs(z-u)
            val-=3*A*L
            q=3*A/(z-u)
            row[n+i]-=q;row[2*n+k]+=q
            for j,v in enumerate(b):
                a=3*L*A**2/(u-v)**2
                row[j]+=a
                t=2*d[j]*a/(u-v)
                row[n+j]+=t
                row[2*n+k]-=t
        F.append(val);J.append(row)
    return F+[sum(d)-1],J+[[O]*n+[zero]*(size-n)]

def invmtx(J):
    # Merely supplies a candidate preconditioner. Verified with intervals.
    m=len(J)
    A=[[v.a/D for v in row]+[float(i==j) for j in range(m)] for i,row in enumerate(J)]
    for i in range(m):
        k=max(range(i,m),key=lambda k:abs(A[k][i]))
        A[k],A[i]=A[i],A[k]
        A[i]=[z/A[i][i] for z in A[i]]
        for k in range(m):
            if k!=i:A[k]=[u-A[k][i]*v for u,v in zip(A[k],A[i])]
    return [[I(round(v*D)) for v in row[m:]] for row in A]
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def local(n):
    x=[I(k*10**6) for k in centers[n]]
    m=len(x)
    F,J=system(n,x)
    K=invmtx(J)
    err=[dot(row,F).mag() for row in K]
    h=O/2000
    z=[v+I(-h.b,h.b) if i<n else v for i,v in enumerate(x)]
    vals,_=system(n,z)
    r=I(max(q.mag().b for q in vals[:2*n+1]))
    R=[h]*n+[r]*(2*n+1)+[10*O]
    p=2*n+1
    L=invmtx([row[n:-1] for row in J[:p]])
    gaps=[(i,j) for i in range(p) for j in range(n) if i!=j]
    rad={(i,j):r+r for i,j in gaps}
    def prep(mat):
        return [(dot(row,F[:p]).mag(),
                 [(O*int(j==i+n)-dot(row,col)).mag() for j,col in enumerate(zip(*J[:p]))],
                 [v.mag() for v in row]) for i,row in enumerate(mat)]
    Lin=prep(L)
    pairs={}
    for i,j in gaps:
        row=[v-w for v,w in zip(L[i],L[j])]
        pairs[i,j]=(dot(row,F[:p]).mag(),
            [(O*(int(k==i+n)-int(k==j+n))-dot(row,col)).mag() for k,col in enumerate(zip(*J[:p]))],
            [v.mag() for v in row])
    def resid():
        E=[zero for _ in range(p)]
        for i,j in gaps:
            z=(x[i+n]-x[j+n]).mag()
            t=rad[i,j]/z
            assert t.b<D
            E[i]+=(R[j]+x[j]*t)*t/(z*(1-t))
        return E
    def estimate(triple,E):
        a,b,c=triple
        return (a+dot(b,R)+dot(c,E)).up()
    for _ in range(10):
        E=resid()
        for i,j in gaps:
            rad[i,j]=I(min(rad[i,j].b,estimate(pairs[i,j],E).b))
        for i in range(p):
            R[n+i]=I(min(R[n+i].b,estimate(Lin[i],E).b))
    print(n,'max relative gap',max((rad[i,j]/(x[i+n]-x[j+n]).mag()).b/D for i,j in gaps))
    for step in range(6):
        E=resid()
        rem=[]
        for j in range(n):
            t=R[j]/x[j]
            assert t.b<D
            rem.append(t**2/(2*(1-t)))
        for i in range(n,p):
            t=[rad[i,j]/(x[i+n]-x[n+j]).mag() for j in range(n)]
            A=[1/(x[i+n]-x[n+j])**2 for j in range(n)]
            alpha=1/(1+dot(A,x))
            V=alpha*sum(A[j]*(R[j]+2*x[j]*t[j]) for j in range(n))
            Re=alpha*sum(A[j]*(x[j]*(3+2*t[j])*t[j]**2+R[j]*(2+t[j])*t[j])/(1-t[j])**2 for j in range(n))
            w=V+Re
            assert w.b<D and all(g.b<D for g in t)
            for j,y in enumerate(t):
                rem[j]+=3*alpha*((Re+w**2/(1-w))*logabs(x[i+n]-x[n+j]).mag()+(w*y+y**2/(2*(1-y)))/(1-w))
        C=[(O*int(i==j)-dot(row,col)).mag() for i,row in enumerate(K) for j,col in enumerate(zip(*J))]
        H=E+rem+[zero]
        new=[err[i]+dot(C[i*m:i*m+m],R)+dot([v.mag() for v in row],H) for i,row in enumerate(K)]
        R=[I(min(a.b,b.b)) for a,b in zip(R,new)]
        for i,j in gaps:rad[i,j]=I(min(rad[i,j].b,(R[n+i]+R[n+j]).b,estimate(pairs[i,j],E).b))
        if step==0: print('Taylor',R[0],R[1],R[n])

    for step in range(3):
        box=[t+I(-q.b,q.b) for t,q in zip(x,R)]
        for j in range(n):
            assert box[j].a>0 and box[2*n+j].b<box[n+j].a and box[n+j].b<box[2*n+j+1].a
        _,J=system(n,box)
        matrix=[[(O*int(i==j)-dot(row,col)).mag() for j,col in enumerate(zip(*J))] for i,row in enumerate(K)]
        radii=[err[i]+dot(row,R) for i,row in enumerate(matrix)]
        if all(a.b<b.a for a,b in zip(radii,R)):
            print('n',n,'outer pole/zero radius numerator',r.b,'strict containment step',step,'scale',D)
            return
        R=[I(min(a.b,b.b)) for a,b in zip(radii,R)]
    raise AssertionError((n,r,R,radii))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    for n in range(3,7):local(n)
