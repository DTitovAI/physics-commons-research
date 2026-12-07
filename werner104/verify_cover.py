"""Independent arithmetic replay. Standard Python >= 3.9. No optimizer or BLAS.
Usage: python3 -I verify_cover.py [file.json.gz] [threshold in thousandths, default 490]
Every trigonometric bound, box exclusion and response test uses integers.
"""
import gzip, json, sys, math, hashlib
from pathlib import Path
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
def check(c,msg='certificate'):
    if not c:raise ArithmeticError(msg)
D=10**33
P=10**13
def rat(a,b=1):
    check(b>0)
    return a*D//b,-((-a*D)//b)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def mul(x,y):
    a,b=x;c,d=y;v=(a*c,a*d,b*c,b*d)
    return min(v)//D,-((-max(v))//D)
def times(x,k):return (x[0]*k,x[1]*k) if k>=0 else (x[1]*k,x[0]*k)
def div(x,k):
    check(k>0);return x[0]//k,-((-x[1])//k)
def inv(x):
    check(x[0]>0);return D*D//x[1],-((-D*D)//x[0])
def mag(x):return max(abs(x[0]),abs(x[1]))
def ab(x):return (0 if x[0]<=0<=x[1] else min(abs(x[0]),abs(x[1])),mag(x))
def atan(q):
    lo=F()
    for j in range(40):lo+=F((-1)**j,(2*j+1)*q**(2*j+1))
    hi=lo+F(1,81*q**81)
    return (int(lo*D),int(hi*D)+1)
PI=sub(times(atan(5),16),times(atan(239),4))
V=inv(times(PI,4))
@lru_cache(None)
def trig(angle):
    # Exact rational degrees. Taylor series reduced to 0..pi/2.
    a=F(angle)%360
    if a>=180:
        s,c=trig(a-180);return times(s,-1),times(c,-1)
    if a>90:
        s,c=trig(180-a);return s,times(c,-1)
    if a==0:return (0,0),(D,D)
    if a==90:return (D,D),(0,0)
    x=div(times(PI,a.numerator),180*a.denominator)
    check(0<x[0]<=x[1]<2*D)
    xx=times(mul(x,x),-1);s=u=x;c=w=(D,D)
    for i in range(1,26):
        u=div(mul(u,xx),(2*i)*(2*i+1))
        w=div(mul(w,xx),(2*i-1)*(2*i))
        s=add(s,u);c=add(c,w)
    # Taylor to degrees 51 and 50. The next bound is < one unit.
    check(2**51*D<math.factorial(51))
    return add(s,(-1,1)),add(c,(-1,1))
def sinv(i):
    a,b=i;check(-90<=a<=b<=180)
    x,y=trig(a)[0],trig(b)[0];return min(x[0],y[0]),D if a<=90<=b else max(x[1],y[1])
def cosv(i):
    a,b=i;check(-90<=a<=b<=180)
    x,y=trig(a)[1],trig(b)[1];return min(x[0],y[0]),D if a<=0<=b else max(x[1],y[1])
def reject(box):
    a,b,f,d,g=box
    if f[0]>g[1] or f[0]+g[0]>180:return True
    M=-trig(2*a[1])[1][0]
    c=cosv(a);s=sinv(a);x=sinv(b);u=sinv(d);y=cosv(b);v=cosv(d)
    if add(mul(s,x),mul(c,mul(y,cosv(f))))[0]>M:return True
    if add(mul(s,ab(u)),mul(c,mul(v,cosv(g))))[0]>M:return True
    h=(f[0]+g[0],min(f[1]+g[1],180))
    if add(mul(x,u),mul(mul(y,v),cosv(h)))[1]<-M:return True
    lhs=mul(c,ab(add(mul(x,mul(v,sinv(g))),mul(u,mul(y,sinv(f))))))
    rhs=mul(s,mul(mul(y,v),sinv(h)))
    return lhs[0]>rhs[1]
def normals(box):
    a,b,f,d,g=box
    for sign in (1,-1):
        yield [(times(trig(h)[0],sign),(0,0),trig(h)[1]) for h in a]
    for l,h,eps in [(b,f,1),(d,g,-1)]:
        out=[]
        for t,u in product(l,h):
            st,ct=trig(t);su,cu=trig(u)
            out.append((st,times(mul(ct,su),eps),times(mul(ct,cu),-1)))
        yield out
def primitives(n,j):
    t=div(times(PI,j),n);s,c=trig(F(180*j,n));p=mul(s,c)
    s2=mul(s,s);c2=mul(c,c)
    polar=[times(c,-1),div(sub(t,p),2),div(c2,2)]
    polar[2]=times(polar[2],-1)
    polar.extend([sub(div(mul(c2,c),3),c),div(mul(s2,s),3),times(div(mul(c2,c),3),-1)])
    azi=[t,s,times(c,-1),div(add(t,p),2),div(sub(t,p),2),div(s2,2)]
    return polar,azi
@lru_cache(None)
def cells(n):
    tab=[primitives(n,k) for k in range(2*n+1)]
    def part(i,t):return [sub(r,l) for l,r in zip(tab[i][t],tab[i+1][t])]
    out=[]
    for i,j in product(range(n),range(2*n)):
        q=part(i,0);w=part(j,1)
        def moment(a,b):return mul(V,mul(q[a],w[b]))
        zz=moment(5,0)
        out.append((moment(0,0),moment(1,1),moment(1,2),moment(2,0),sub(moment(3,3),zz),sub(moment(3,4),zz),moment(3,5),moment(4,2),moment(4,1)))
    for l in range(9):
        s=sum((p[l][0] for p in out));t=sum((p[l][1] for p in out));check(s<=D*(l==0)<=t,'moment sum')
    return out
def transform(item):
    # Given an approximate measurable partition, subtract its traceless
    # quadratic part exactly and add a common uniform offset to retain positivity.
    n,idx,exception=item
    check(type(n)==int and 2<=n<=100 and len(idx)==2*n*n)
    check(all(type(j)==int and 0<=j<4 for j in idx))
    pts=cells(n)
    z=[[(0,0)]*9 for _ in range(4)]
    ex={row[0]:row[1:] for row in exception};check(len(ex)==len(exception))
    for j in ex:
        q=ex[j];check(type(j)==int and 0<=j<len(idx) and len(q)==4 and all(type(a)==int and a>=0 for a in q) and sum(q)==P)
    for t,(lab,row) in enumerate(zip(idx,pts)):
        opts=[(lab,P)] if t not in ex else enumerate(ex[t])
        for j,h in opts:
            if h:z[j]=[add(a,times(b,h)) for a,b in zip(z[j],row)]
    eps=61*max(mag(x) for line in z for x in line[4:])
    used=[i for i in range(4) if z[i][0][1]>0];check(len(used)>0)
    for i in used:
        check(z[i][0][0]>0)
        z[i][0]=add(z[i][0],(eps,eps))
        if i>=2:check(times(z[i][2],5-2*i)[0]>=0,'azimuth sign')
    return z,used,eps
def main(file,target):
    blob=file.read_bytes()
    doc=json.loads(gzip.decompress(blob));check(doc['failed']==[])
    R=rat(target,1000)
    check(0<target and trig(79)[0][0]>2*R[1],'antipodal case')
    check(trig(108)[1][0]*3>-D,'diameter')
    check(target*target*2*20000**2>13749**2*1000**2,'threshold')
    w=doc['witness'];stat=Counter();minmargin=D*P;maxerr=0
    @lru_cache(None)
    def model(i):return transform(w[i])
    def visit(t,box):
        nonlocal minmargin,maxerr
        if type(t)==list:
            k,l,r=t;check(type(k)==int and 0<=k<5)
            a,b=box[k];mid=(a+b)/2
            visit(l,box[:k]+((a,mid),)+box[k+1:])
            visit(r,box[:k]+((mid,b),)+box[k+1:])
            return
        check(type(t)==int)
        if t<0:
            check(reject(box),'failed geometric exclusion');stat['excluded']+=1;return
        check(0<=t<len(w))
        data,used,e=model(t);maxerr=max(e,maxerr)
        for j,ns in enumerate(normals(box)):
            if j not in used:continue
            q=data[j];rhs=mul(q[0],R)[1]
            for v in ns:
                gap=sum(mul(u,z)[0] for u,z in zip(v,q[1:4]))-rhs
                check(gap>0,('support corner',t,j,box,gap))
                minmargin=min(minmargin,gap)
        stat['covered']+=1
    visit(doc['tree'],tuple((F(a),F(b)) for a,b in [(54,79),(0,90),(0,90),(-90,90),(0,180)]))
    print('SHA256',hashlib.sha256(blob).hexdigest())
    print('PASS',dict(stat),'tables used',model.cache_info().misses,'out of',len(w))
    print('Minimum unnormalized slack numerator',minmargin,'maximum uniform repair numerator',maxerr,'denominator',D*P)
    print('r =',F(target,1000),'v = r sqrt(2) > 13749/20000 in the stated class')
if __name__=='__main__':
    main(Path(__file__).with_name('sharp.json.gz') if len(sys.argv)<2 else Path(sys.argv[1]),490 if len(sys.argv)<3 else int(sys.argv[2]))
