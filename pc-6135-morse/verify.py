"""Directed enclosures for the two pressure derivatives. Python 3, standard library.
The units of each endpoint before the compact sign test are 10**-55.
"""
import sys,math
from functools import lru_cache

def require(p,*ctx):
    if not p: raise ArithmeticError(ctx)
AUDIT=("--audit" in sys.argv)
B=10**(60 if AUDIT else 55)
def up(x,d): return -((-x)//d)
class I:
    __slots__=('l','h')
    def __init__(self,l,h=None):
        if h is None: self.l=self.h=l*B
        else:self.l,self.h=l,h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,y):
        if isinstance(y,int):return I(self.l+B*y,self.h+B*y)
        if isinstance(y,C):return NotImplemented
        return I(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        if isinstance(y,int):return I(self.l*y,self.h*y) if y>=0 else I(self.h*y,self.l*y)
        if isinstance(y,C):return NotImplemented
        a,b,c,d=self.l,self.h,y.l,y.h
        p=a*c,a*d,b*c,b*d
        return I(min(p)//B,up(max(p),B))
    __rmul__=__mul__
    def inv(self):
        require(self.l*self.h>0,'zero denominator')
        return I(B*B//self.h,up(B*B,self.l))
    def __truediv__(self,y):
        if isinstance(y,int) and y>0:return I(self.l//y,up(self.h,y))
        return self*(I(y) if isinstance(y,int) else y).inv()
    def __rtruediv__(self,y):return self.inv()*y
    def norm(self):return max(-self.l,self.h)
    def __repr__(self):return f'[{self.l/B:.7g},{self.h/B:.7g}]'
class C:
    __slots__=('r','i')
    def __init__(self,r,i=I(0)):
        self.r,self.i=I(r) if isinstance(r,int) else r,i
    def __neg__(self):return C(-self.r,-self.i)
    def __add__(self,y):
        if isinstance(y,C):return C(self.r+y.r,self.i+y.i)
        return C(self.r+y,self.i)
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        if isinstance(y,C):return C(self.r*y.r-self.i*y.i,self.r*y.i+self.i*y.r)
        return C(self.r*y,self.i*y)
    __rmul__=__mul__
    def inv(self):
        a=(self.r*self.r+self.i*self.i).inv()
        return C(self.r*a,-self.i*a)
    def norm(self):return self.r.norm()+self.i.norm()
def atan_small(d):
    val=sum((-1)**j*I(1)/(d**(2*j+1)*(2*j+1)) for j in range(48))
    require(d**97>B)
    return val+I(-1,1)
pi=16*atan_small(5)-4*atan_small(239)
q=math.isqrt(3*B*B)
L=2*pi/I(q,q+1)
sig=34*pi/100
tau=54*pi/100
eta=48*pi/100
def ec(z):
    # e^z. Exact reduction, Taylor, and remainder in each component.
    n=max(0,(z.norm()*16//B).bit_length())
    a=z*(I(1)/(1<<n))
    require(a.norm()<=B//8)
    v=C(1)
    for j in range(36,0,-1): v=1+a*v*(I(1)/j)
    require(2*B<8**37*math.factorial(37))
    v=v+C(I(-1,1),I(-1,1))
    for _ in range(n): v=v*v
    return v
@lru_cache(32000)
def ep(l,h):return ec(C(I(l,h))).r
def exp(x):return ep(x.l,x.h)
R=[0,1,3,4,7,9,12,13,16,19,21,25,27,28,31]
nodes=R[1:]+[36+r for r in R]
J=len(nodes)*2
def rate(n):return tau if n<36 else eta
def coeff(a,t):
    # Frequencies j*pi/36. Center a<0 denotes the slow product.
    mult=2 if a<36 else 1
    k=pi*mult/72
    p={0:C(1)}
    for r in (R if mult==2 else [0]+nodes):
        g=ec(C(0,2*k*r))
        gg=C(g.r,-g.i)
        m={mult:-g,0:C(2),-mult:-gg}
        if r==a:
            m={0:C(4*k*k)} if t==0 else {mult:C(0,k)*g,-mult:-C(0,k)*gg}
        d={}
        for i,x in p.items():
            for j,y in m.items():d[i+j]=d.get(i+j,0)+x*y
        p=d
    # conjugate pairs combined; coefficients for Re sum, j>=0
    return {(0 if a==-1 else mult,j):x*(2 if j else 1) for j,x in p.items() if j>=0}
def frequency(key):
    k,j=key
    return C([sig,eta,tau][k],j*pi/36)
def matrix_inverse(M):
    # Enclose the exact inverse by Gaussian operations.
    D=[[v for v in row]+[I(int(i==j)) for j in range(J)] for i,row in enumerate(M)]
    for i in range(J):
        k=max(range(i,J),key=lambda j:D[j][i].norm())
        D[i],D[k]=D[k],D[i]
        v=D[i][i].inv()
        D[i][i]=I(1)
        for r in range(i+1,2*J):D[i][r]=D[i][r]*v
        for j in range(J):
            if j==i:continue
            v=D[j][i]
            D[j][i]=I(0)
            for r in range(i+1,2*J):D[j][r]=D[j][r]-v*D[i][r]
    return [row[J:] for row in D]
def colnorm(M):
    return I(0,max(sum(x.norm() for x in col) for col in zip(*M)))
def matvec(M,v):
    return [sum((a*b for a,b in zip(row,v)),I(0)) for row in M]
def system():
    funcs=[coeff(n,d) for n in nodes for d in (0,1)]+[coeff(0,0),coeff(-1,0)]
    keys=sorted({k for f in funcs for k in f})
    require(sorted({(a*a+a*b+b*b)%36 for a in range(36) for b in range(36)})==R)
    X={k:frequency(k) for k in keys}
    T={k:L*X[k].inv() for k in keys}
    Y={k:L*T[k] for k in keys}
    P=[];Q=[]
    for n in nodes:
        for d in [0,1]:
            for rows,F,tr in [(P,X,False),(Q,Y,True)]:
                # Origin of the two direct pins: P vanishes at every contact.
                # Use exact Hermite zeros rather than subtracting exponentials.
                v={k:ec((rate(n)-z)*n)*(T[k] if tr else 1)*(-z if d else 1) for k,z in F.items()}
                row=[]
                for j,f in enumerate(funcs):
                    a=nodes[j//2] if j<J else (0 if j==J else -1)
                    if not tr and (a<0 or (n-a)%(36 if a<36 else 72)):
                        row.append(I(0))
                    else:
                        row.append(sum((v[k]*u).r for k,u in f.items()))
                rows.append(row)
    inv=[matrix_inverse([[x+s*y for x,y in zip(p[:J],q[:J])] for p,q in zip(P,Q)]) for s in (1,-1)]
    norms=[colnorm(M) for M in inv]
    print('inverse 1-norms',norms,flush=True)
    require(max(x.h for x in norms)<100*B)
    # solve for two functions by the sum and difference of samples
    A,D=inv
    left=[[ (x+y)/2 for x,y in zip(p,q)] for p,q in zip(A,D)]
    right=[[ (x-y)/2 for x,y in zip(p,q)] for p,q in zip(A,D)]
    pin=I(394)/100
    bar=I(54)/1000
    fix=[[pin,-bar],[pin,bar]]
    offset=[[-sum(p[J+j]*fix[i][j]+q[J+j]*fix[1-i][j] for j in range(2)) for p,q in zip(P,Q)] for i in (0,1)]
    H=[]
    for i,(M,N) in enumerate(((left,right),(right,left))):
        u=matvec(M,offset[0]);v=matvec(N,offset[1])
        H.append([row+[x+y] for row,x,y in zip(M,u,v)]+[[I(0)]*J+[x] for x in fix[i]])
    return funcs,keys,X,T,Y,H


def power(v,n):
    r=I(1)
    for _ in range(n):r=r*v
    return r
def product_tests(funcs,keys,X,T,Y,H):
    # Check shape and analytic estimates used in the proof.
    require(3627*B<L.l*1000 and L.h*1000<3628*B)
    require(sig.l*1000>1068*B and sig.h*1000<1069*B)
    require((tau-sig).l*1000>628*B and (eta-sig).l*1000>439*B)
    for k in keys:
        require((Y[k].r-sig).l*1000 >= (690 if k[0]==0 else 1100)*B)
        for z in (X[k],Y[k]):
            require((z.r*z.r+z.i*z.i).h<169*B)
            w=sig-z
            require((w.r*w.r+w.i*w.i).h<196*B)
    for f in funcs:
        require(sum(x.norm() for x in f.values())<160*B)
        require(sum((x*T[k]).norm() for k,x in f.items())<400*B)
    P=funcs[-1]
    def at(s,d):return sum((v*ec((sig-X[k])*s)*cpow(sig-X[k],d)).r for k,v in P.items())
    for n,m in zip(R,R[1:]+[36]):
        val=at(I(n),2)/2
        require(val.l*100>15*B and (at(I(n),3)/(6*val)).norm()<3*B)
        require((4*at(I(m+n)/2,0)/((m-n)**2)).l*100>(68 if n in (21,25,27,28,31) else 5)*B)
        if n in (21,25,27,28,31):require(val.l*100>68*B)
    for s,limits in [(23,[10,4100,63]),(31,[1,121,1])]:
        for k0,cap in enumerate(limits):
            M=0
            for f in funcs:
                total=0
                for k,x in f.items():
                    if k[0]!=k0:continue
                    for a,z in [(x,X[k]),(x*T[k],Y[k])]:
                        if k0==0 and z is X[k]:continue  # omit the direct slow term only
                        u=sig-z
                        total+=(a*u*u*exp(u.r*s)).norm()
                M=max(M,total)
            require(10**6*M<cap*B,'far',s,k0,M/B)
    # alias, Fourier, and tail operator bounds
    require(exp(-I(628)*72/1000).h*10**20<3*B)
    require(exp(-I(439)*108/1000).h*10**20<3*B)
    require(exp(-I(69)*72/100).h*10**22<3*B)
    require(exp(-I(11)*72/10).h*10**34<B)
    print('finite products, double zeros and exponential envelopes verified',flush=True)
def cpow(v,d):
    p=C(1)
    for _ in range(d):p=p*v
    return p

# Output columns use a,d (value and derivative at 1) and the scaled
# value, derivative pairs for 3,...,21. Larger contacts are treated by norm.
NC=20
def colmap(H):
    a=exp(tau)
    return [[[row[0]*a-sig*row[-1],row[1]*a-row[-1]]+row[2:NC] for row in h] for h in H]
def fieldmap(funcs,keys,T,H):
    # Fourier pairs of the two finite profiles, including the slow product.
    res=[]
    for m in (0,1):
        out=[]
        for i in (m,1-m):
            for k in keys:
                f=[(j,y[k]) for j,y in enumerate(funcs) if k in y]
                out.append([sum((x*H[i][j][h] for j,x in f),C(0))*(1 if i==m else T[k]) for h in range(NC)])
        res.append(out)
    return res

# Fixed grid of Taylor series for the two finite profiles multiplied by exp(sig*s).
# We enclose each projected coefficient by a sum of integer centers with a
# uniform rigorous error. The two-vector dot product is real(complex product).
D=12
GRID=32 if AUDIT else 16
U=10**24
def ctr(x):
    v=x.l*U//B
    require(x.h*U-v*B<=100*B and abs(v)<=10**7*U,'compression',x)
    return v
def tables(funcs,keys,X,T,Y,H):
    coeffs=fieldmap(funcs,keys,T,H)
    columns=[]
    for f in coeffs:
        columns.append([[ctr(z.r) for z in p]+[-ctr(z.i) for z in p] for p in zip(*f)])
    z=[sig-v[k] for v in [X,Y] for k in keys]
    step=[ec(a*(I(1)/GRID)) for a in z]
    row=[ec(a*(I(1)/(2*GRID))) for a in z]
    # At most 300 real terms. 300*(2*10^7 + 1)*10^-22 < 10^-12.
    require(2*len(row)<=300)
    result=[]
    for b in range(23*GRID):
        v=row
        out=[[],[]]
        for d in range(D+1):
            p=[ctr(w.r) for w in v]+[ctr(w.i) for w in v]
            for i in (0,1):
                out[i].append([sum(map(int.__mul__,p,c)) for c in columns[i]])
            if d<D:
                h=I(1)/(d+1)
                v=[(w*a)*h for w,a in zip(v,z)]
        result.append(out)
        row=[x*y for x,y in zip(row,step)]
    print('Taylor centers',len(result),'order',D,flush=True)
    return result

# Compact t interval plus analytic last box. Input arithmetic still at 55 places.
def hull(x,y):return I(min(x.l,y.l),max(x.h,y.h))
def span(z):return I(-z,z)
def enclose_exp(x):
    return I(exp(I(x.l,x.l)).l,exp(I(x.h,x.h)).h)
def power_sums(t):
    # n<=18. Tail by r(n)<=16 n.
    s0=I(0);s1=I(0);s2=I(0)
    r=enclose_exp(-t)
    require(0<=r.l<=r.h and r.h*1000<27*B)
    for n,c in ((1,6),(3,6),(4,6),(7,12),(9,6),(12,6),(13,12),(16,6)):
        a=power(r,n-1)*c
        s0+=a;s1+=a*n;s2+=a*n*(n-1)
    e=I(0,B//10**21)
    return r,s0+e,s1+e,s2+e
@lru_cache(20000)
def inputs(i,l,h):
    t=I(l,h)
    if h==0:
        a,d=(I(-1),I(-B//10**30,0)) if not i else (I(0,up(B,63)),I(-1))
        v=None
        x=[a,d]+[span(B//10**30)]*(NC-2)
    else:
        r,p,q,w=power_sums(t)
        if i==0:
            m=t*w/q
            a=I(-1);d=-t*m/(1-m);v=d-t
        else:
            c=r*((t-2)*q+t*w)/(1+r*(p-t*q))
            d=I(-1);v=1/(t*(1+c)-1);a=v*(1+c)
        x=[a,d]
        for n in nodes[1:NC//2]:
            y=n-1
            f=enclose_exp(tau*n-t*y)
            x.extend([(a+v*y)*f,(d-t*v*y)*f])
    return t,a,d,v,x

def norm_ok(p,H):
    t,a,d,v,x=p
    if sum(q.norm() for q in x)>40*B:return False
    if d.norm()>2*B or a.norm()>2*B:return False
    w=-d-sig*a
    if 54*w.l<30*B or 54*w.h>100*B:return False
    if a.l<0 and d.norm()*10>B:return False
    if a.l>=0 and v is not None and v.norm()>B:return False
    s=[matvec(h,x) for h in H]
    base=sum(r.norm() for z in s for r in z[:28]+z[J:J+1])
    extra=sum(r.norm() for z in s for r in z[28:J])
    return base<390*B and 100*extra<99*B
# Error for derivatives 0,1,2 on a grid cell. Includes infinite contacts.
def error_constants(jcell):
    ee=[]
    for j in range(3):
        require(GRID>=16)
        e=I(400000*14**(D+1))/(32**(D+1-j)*math.factorial(D+1-j))
        e+=I(600*14**j)/10**8*exp(-I(43)*jcell/(100*GRID*2))
        e+=I(1)/10**8
        ee.append(e.h)

    return ee
MUL=[[math.factorial(n)//math.factorial(n-j) if n>=j else 0 for n in range(D+1)] for j in range(3)]
def project(R,x):
    # Taylor coefficients with intervals in the parameter
    a=[p.l for p in x]
    b=[p.h for p in x]
    out=[]
    for row in R:
        lo=hi=0
        for u,y,z in zip(row,a,b):
            if u>=0:lo+=u*y;hi+=u*z
            else:lo+=u*z;hi+=u*y
        out.append(I(lo//(U*U),up(hi,U*U)))
    return out
def pv(P,u,j):
    s=I(0)
    for n in range(D,j-1,-1):s=s*u+P[n]*MUL[j][n]
    return s+span(ERR[j])
def WV(p,s,j):
    t,a,d,v,x=p
    y=s-1
    if v is None:
        # Only lower bounds are used in this branch.
        if j==2:
            require(s.l*32>=95*B)
            return I(-B//10**40,0) if a.l<0 else I(0)
        require(j==0)
        if a.l<0:
            dd=I(-B//10**30,0)
            w=-1+(dd-64)*y
        else:
            if s.l>=B:return I(0)
            require(32*s.h<=31*B)
            w=s/64
        return w*enclose_exp(-64*y+sig*s)
    a1=a+v*y
    z=t-sig
    f=enclose_exp(-t*y+sig*s)
    if j==0: return a1*f
    if j==1: return (v-z*a1)*f
    return z*(z*a1-2*v)*f
def loc(j):
    l=I(j)/(GRID*2)
    h=I(j+1)/(GRID*2)
    mid=I(2*(j//2)+1)/(GRID*2)
    n=(j+GRID)//(2*GRID)
    touch=n in nodes and (l.l>=n*B-B//32 and h.h<=n*B+B//32)
    return l.l,h.h,mid,touch
# Remove the affine jet at a nearby contact *before* boxing the
# parameters. The same subtracted linear function occurs on both sides.
@lru_cache(512)
def shifted_rows(mid,c,n):
    q=I(c,c)-I(mid,mid)
    h=(mid*GRID)//B
    x=I(c,c)-n
    A=exp(sig*n-(tau*n if n!=1 else I(0)))
    j=nodes.index(n)*2
    output=[]
    for d in (0,1):
        r=[]
        for k in range(NC):
            u=I(0)
            for w in range(D,d-1,-1):
                a=TABLE[h][0][w][k]
                u=u*q+I(a*B//(U*U),up(a*B,U*U))*MUL[d][w]
            if k==j:u-=A*(sig if d else 1+sig*x)
            if k==j+1:u-=A*(1 if d else x)
            r.append(u)
        output.append(r)
    return output

@lru_cache(32768)
def moment(z):
    if not z:return I(1),I(1)/2
    x=I(z,z); y=exp(-x)
    return (1-y)/x,(1-(1+x)*y)/(x*x)
def subtract(p,mid,c,n):
    t,a,d,v,x=p
    z=t-sig; y=I(c,c)-n
    u=z*y
    w=moment(u.h);r=moment(u.l)
    e0,e1=[hull(g,h) for g,h in zip(w,r)]
    j=nodes.index(n)*2
    A=x[j];G=x[j+1]+sig*A
    H=exp(sig*n-(tau*n if n!=1 else I(0)))
    val=-H*y*y*z*(A*z*e1+G*e0)
    der=-H*y*z*(G*e0+(G+z*A)*enclose_exp(-u))
    a0,a1=matvec(shifted_rows(mid.l,c,n),x)
    return val-a0+span(ERR[0]),der-a1+span(ERR[1])
def good(i,p,K,m,mid,touch,lo,hi):
    # K=0 real, K=1 Fourier. q is the interval relative to the Taylor center.
    s=I(lo,hi)
    q=s-mid
    if K:
        if touch:return pv(m,q,2).l>0
        if i==0 and lo==0:return pv(m,q,1).l>0
        if pv(m,q,0).l>0:return True
        r=(hi-lo+1)//2
        z=I((lo+hi)//2,(lo+hi)//2)-mid
        return pv(m,z,0).l>up(r*pv(m,q,1).norm(),B)
    if touch and lo<2*B and p[0].l>=24*B:return pv(m,q,2).h<30*B
    if p[3] is None:
        if i==1 and hi<=B//2:
            return pv(m,q,1).h<10**8*B
        if touch:return (WV(p,s,2)-pv(m,q,2)).l>0
        return (WV(p,s,0)-pv(m,q,0)).l>0
    if touch:return (WV(p,s,2)-pv(m,q,2)).l>0
    if i==1 and lo==0:return (WV(p,s,1)-pv(m,q,1)).l>0
    if (WV(p,s,0)-pv(m,q,0)).l>0:return True
    c=(lo+hi)//2
    y=I(c,c)
    z=y-mid
    r=I(hi-c,hi-c)
    n=(c+B//2)//B
    if n in (1,3,4):
        a,d=subtract(p,mid,c,n)
    else:
        a=WV(p,y,0)-pv(m,z,0)
        d=WV(p,y,1)-pv(m,z,1)
    if a.l<=0:return False
    dd=WV(p,s,2)-pv(m,q,2)
    return (a+d*span(r.h)+dd*I(0,(r*r/2).h)).l>0
def run_checks(H,tab):
    global ERR,TABLE
    TABLE=tab
    print('near-zero error bounds',*[v/B for v in error_constants(0)],flush=True)
    for i in (0,1):
        leaves=[0,0]
        @lru_cache(None)
        def checknorm(l,h):
            p=inputs(i,l,h)
            return norm_ok(p,H)
        def boxes(l,h):
            if checknorm(l,h):return [(l,h)]
            require(h-l>B//10**5,'norm',i,l/B,h/B)
            u=(l+h)//2
            return boxes(l,u)+boxes(u,h)
        cuts=([3627,3800,4250,4750,5500,6800,9000,13000,19000,24000,36000,51000,64000]
              if AUDIT else [3627,4000,5000,7000,10000,16000,24000,40000,64000])
        start=sum((boxes(l*B//1000,h*B//1000) for l,h in zip(cuts,cuts[1:])),[])+boxes(64*B,0)
        print('initial boxes',i,len(start),flush=True)
        for j in range(GRID*2*23):
            lo,hi,mid,touch=loc(j)
            ERR=error_constants(j)
            for K in (0,1):
                R=tab[j//2][K]
                def split(l,h,left,right,depth=0,m=None):
                    p=inputs(i,l,h)
                    if m is None:m=project(R,p[4])
                    if good(i,p,K,m,mid,touch,left,right):
                        leaves[K]+=1
                        return
                    require(depth<32,'unresolved',i,K,j,(l/B,h/B),(left/B,right/B),touch)
                    u=(l+h)//2;v=(left+right)//2
                    def space_first():
                        if not h or (left==0 and depth%5==3):return True
                        if right-left<=B//65536:return False
                        q=inputs(i,u,u)
                        return not good(i,q,K,project(R,q[4]),mid,touch,left,right)
                    if space_first():
                        split(l,h,left,v,depth+1,m);split(l,h,v,right,depth+1,m)
                    else:
                        split(l,u,left,right,depth+1);split(u,h,left,right,depth+1)
                for l,h in start:split(l,h,lo,hi)
            if j%(GRID*8)==0:print("progress",i,j//(GRID*2),leaves,flush=True)
        print('verified family',i,leaves,flush=True)

if __name__=='__main__':
    print('decimal places',len(str(B))-1,'Taylor grid',GRID,flush=True)
    args=system()
    product_tests(*args)
    cols=colmap(args[-1])
    run_checks(cols,tables(*args[:-1],cols))
    print("PASS: both profiles, both parameter families")
