"""Finite parts of the three-mode proof. Run with Python >=3.9 and C++17."""
import os,subprocess,tempfile,sys
from pathlib import Path
assert __debug__
os.chdir(Path(__file__).resolve().parent)
import math,itertools
L=list(set(tuple(x*t for x in p)for t in (100,-100) for p in itertools.product((0,1),repeat=3)))
Z=L+[(200,100,100),(-200,-100,-100)]
WIDTHS=[(4,45),(5,58),(6,66),(7,72),(8,76),(9,80),(10,83),(12,87),(14,90),(16,92),(18,94),(20,96),(24,97),(28,98)]
def wid(j):
 return max(x for n,x in WIDTHS if n<=j)
def right(v,d):return list(itertools.product(*[(wid(j*d),-wid(j*d)) for j in v]))
def works(v,w,V,t):
 n,m,k=v;a,b,c=w
 # horizontal slice through the hull projected transversely
 ps=[(a*x+b*y+c*z,(n*y-m*x if c else k*x-n*z)) for x,y,z in V]
 if max(p[0] for p in ps)<t:return False
 vals=[(i,1)for h,i in ps if h==t]+[(i*(l-t)+j*(t-h),l-h)for h,i in ps if h<t for l,j in ps if l>t]
 x,y=X,Y=vals[0]
 for i,j in vals:
  if x*j>i*y:x,y=i,j
  if X*j<i*Y:X,Y=i,j
 return X*y-x*Y>=400*abs(c or b)*y*Y

# d = 0 means the first frequency is 3 and its phase has extra room.
def tryw(v,w,d,full=False):
 VV=Z if d==0 else L
 if works(v,w,VV,200):return True
 if not d:return False
 R=right(v,d)
 if works(v,w,R,200):return True
 if sum(w)%2:
  for t in ([100,50,150,25,75,125,175,0,200] if full else [100]):
   if works(v,w,VV,t) and works(v,w,R,200-t):return True
 return False
def rels(v,K):
 n,m,k=v
 for a in range(0,K+1):
  for b in range(-K,K+1):
   if not (a>0 or b>0) or (n*a+m*b)%k:continue
   c=-(n*a+m*b)//k
   if math.gcd(a,b,c)==1:yield(a,b,c)
def check(v,d):
 n,m,k=v
 for a,b,c in rels(v,max(5,math.isqrt(k))):
  h=max(max(a,0)+max(b,0)+max(c,0),max(-a,0)+max(-b,0)+max(-c,0))
  if k*(h-2)>=4*max(abs(a),abs(b))*h:return True
  if tryw(v,(a,b,c),d):return True
 return False
def remaining():
 for k in range(3,144):
  for m in range(2,k):
   for n in range(1,m):
    v=n,m,k
    if math.gcd(n,m,k)!=1:continue
    for d in ([0] if n in (1,3)else [])+[(3+n)//n]:
     if not check(v,d) and not any(tryw(v,w,d,True) for w in rels(v,10)):yield v,d

from fractions import Fraction as F
from math import isqrt
M=32768
S=10**7
def cos_bounds(j):
    j=min(j,4*M-j)
    if j>M:
        l,h=cos_bounds(2*M-j)
        return -h,-l
    if j==M:return 0,0
    if j==0:return S,S
    D=10**15
    z=3141592653589793*j//(2*M)
    t=ans=D
    for i in range(1,14):
        t=t*z*z//(D*D*(2*i-1)*(2*i))
        ans+=(-1)**i*t
    return (ans-200)*S//D,(ans+200)*S//D+1
def threshold(n):
    T=F(8*n,3*(n-2))**2*F(3*(n-2),4*n)**n
    return isqrt((S*S*T.numerator)//T.denominator)+1
def table(n,m,k,d,G=96):
    f,g,h=n*d,m*d,k*d
    def V(r):return F(f,3)*(3*r*r-4)/r**f
    def B(r):return S*F(n,m)*r**(g-f)
    def C(r):return S*F(n,k)*r**(h-f)
    u=F(4*f,3*(f-2))
    tab=[]
    for j in range(G):
        a,b=1+F(j,G),1+F(j+1,G)
        U=threshold(f) if a*a<=u<=b*b else int(S*max(V(a),V(b)))+1
        tab.append([int(B(a)),int(B(b))+1,int(C(a)),int(C(b))+1,U])
    assert max(abs(t) for row in tab for t in row)<2**63
    return sorted(tab,key=lambda row:-row[-1])
def feed(path,tests):
    with open(path,'w') as f:
        for j in range(4*M):print(*cos_bounds(j),file=f)
        print(len(tests),file=f)
        for job in tests:
            rows=table(*job)
            print(*job,len(rows),file=f)
            for row in rows:print(*row,file=f)
def angular123():
    # At d >= 6 cover (1,2,3) by closed squares. Phase units are 1/64 of a quarter turn.
    G=64
    def dist(x):return (x+2*G)%(4*G)-2*G
    widths=[wid(6*j) for j in (1,2,3)]
    def valid(a,b,r):
        x,y,z=r,2*r+a,3*r+b
        if all(100*(abs(dist(t))+e)<=G*w for t,e,w in zip((x,y,z),(0,1,1),widths)):
            return True
        x,y,z=map(lambda u:dist(u-2*G),(x,y,z))
        return (abs(x)<=G and abs(y)+1<=G and abs(z)+1<=G and
                abs(y-x)+1<=G and abs(z-x)+1<=G and abs(y-z)+2<=G)
    # Centers are odd integers and the first phase offset ranges over half a circle.
    for a in range(1,2*G,2):
        for b in range(1,4*G,2):
            assert any(valid(a,b,r) for r in range(4*G))
    print('1:2:3 positive/negative angular cover from multiplier 6:',2*G*G,'squares')
def jobs():
    for j,x in WIDTHS:
        assert cos_bounds((M*x+99)//100)[0]>threshold(j)
    angular123()
    small=list(remaining())
    print('uncovered by first slices (including cubic flag):',len(small))
    work=[]
    for v,d in small:
        if not d:
            assert v[0] in (1,3)
            work.append((*v,3//v[0]))
            continue
        for u in range(d,31):
            if (v==(1,2,3) and u>=6) or any(tryw(v,w,u,True) for w in rels(v,10)):break
            work.append((*v,u))
        else:raise AssertionError(v)
    assert len(work)==21 and all(n*d>=3 and k*d<=25 for n,m,k,d in work)
    print('finite supports:',len(work))
    return work
if __name__=='__main__':
    J=jobs()
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        feed(p/'intervals',J)
        subprocess.run([os.environ.get('CXX','c++'),'-O2','-std=c++17','boxes.cpp','-o',str(p/'boxes')],check=True)
        with (p/'intervals').open('r') as f:
            result=subprocess.run([str(p/'boxes')],stdin=f,capture_output=True,text=True)
        print('degrees | nodes | contact leaves | radial leaves')
        print(result.stdout,end='')
        if result.stderr:print(result.stderr,file=sys.stderr)
        result.check_returncode()
        totals=[0,0]
        for row,job in zip(result.stdout.splitlines(),J):
            i,j,k,h,c,b=map(int,row.split())
            assert (i,j,k)==tuple(x*job[-1] for x in job[:3]) and h+1==2*(c+b)
            totals[0]+=c
            totals[1]+=b
        assert len(result.stdout.splitlines())==len(J)
        print('closed leaves',sum(totals),totals)
