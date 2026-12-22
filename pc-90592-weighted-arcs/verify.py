"""PC-90592. Run as python3 verify.py. Only the standard library is used."""
import sys
from bisect import bisect_left
from math import factorial
if not __debug__:raise RuntimeError("Enable assertions")
N=512
bonus=25000
SCALE=10**6; L=654271; K=389694

# Clockwise trapping quadrilateral. Each edge gives a quadratic in the
# parameter of the input edge. Check its endpoints and any interior minimum.
from fractions import Fraction as F
S=[(F(-931,500),F(49,25)),(F(231,125),F(931,1500)),(F(1743,1000),F(-49,75)),(F(-371,250),F(-7,3))]
pairs=list(zip(S,S[1:]+S[:1]))
def side(P,Q,X):
 return (X[0]-P[0])*(Q[1]-P[1])-(X[1]-P[1])*(Q[0]-P[0])
assert all(F(-1862,1000)<=x<=F(1848,1000) and abs(y)<3 for x,y in S)
assert side(*pairs[3],(F(-156,100),)*2)<0
for p,q in pairs:
 assert min(side(p,q,s) for s in S)>=0
 for a,b in pairs:
  def fn(t):
   x,y=(z+t*(w-z) for z,w in zip(a,b))
   return side(p,q,(F(7,5)+F(3,10)*y-x*x,x))
  A=(fn(1)+fn(-1))/2-fn(0);B=fn(1)-fn(0)-A
  m=min(fn(0),fn(1))
  if A>0 and -2*A<B<0:m=min(m,fn(-B/(2*A)))
  assert m>0

def poly(x,n):
    return sum(x**i/factorial(i) for i in range(n+1))
def low(x):
    return poly(x,31) # Taylor remainder has positive sign, including x<0
assert low(F(-4))>F(183156388887,10**13)
# For x>=0, log(x+sqrt(x*x+.3)) - k Q(x) is strictly concave.
k=F(K,SCALE); ell=F(L,SCALE); b=F(3,10)
def Q(x):return x*x+F(7,10)*x-F(7,5)
def below(x,target):
    t=low(target+k*Q(x))-x
    assert t>0 and t*t>x*x+b
def rising(x):
    return (x*x+b)*(k*(2*x+F(7,10)))**2<1
a=F(883896,10**6); d=F(883897,10**6)
assert rising(a) and not rising(d)
assert (a*a+b)*(k*(2*a+F(7,10))+F(1,1000))**2>1
below(a,ell-F(1,10**9))
below(F(70,100),ell-F(bonus,SCALE))
below(F(108,100),ell-F(bonus,SCALE))

# Boundary value and rescaling estimates.
m=F(139,100); M=F(217,100); gap=m-1-b
assert gap>0 and M+b/m<F(12,5)
assert 2/gap<23
assert 2*(1+b)/(gap*m*(1-b/m**2))<25
assert F(50,256)<F(1,5) # atan(2)-atan(1) > 1/5
assert 250+1+23*9<256**2 and 101+23*4<16**2
assert 257*64==16448
# Pressure. Lower Taylor sums for positive arguments.
assert low(F(25,1000)*599)>3000000
assert F(155,100)**2>F(12,5)
assert F(155,100)+F(5*16448,3000000)<low(F(456,1000))
assert 599*L+456000<600*653941

def down(i):return min(i*i,(i+1)**2)
def up(i):return max(i*i,(i+1)**2)
def valid(i,j):return not (100*(i+1)<-156*N and 100*(j+1)<-156*N)
def images(i,j):
    return range((14*N*N+3*j*N-10*up(i)-1)//(10*N),(14*N*N+3*(j+1)*N-10*down(i))//(10*N)+1)
lo=(-1862*N-1)//1000;hi=1848*N//1000
I=range(lo,hi+1)
def prune():
    # For fixed x box the y range maps to overlapping intervals of successor boxes.
    incoming={i:set() for i in I}
    for i in I:
        for z in range(max(lo,images(i,lo).start),min(hi+1,images(i,hi).stop)):
            if valid(z,i):incoming[z].add(i)
    for rep in range(60):
        new={i:set() for i in I}
        for i in I:
            for j in incoming[i]:
                if not valid(i,j):continue
                for z in images(i,j):
                    if lo<=z<=hi and i in incoming[z]:new[z].add(i)
        if incoming==new:break
        incoming=new
    return {(i,j):[z for z in images(i,j) if lo<=z<=hi and i in incoming[z]] for i in I for j in incoming[i] if valid(i,j)}
# B(z) B(x) B(y) Frobenius square times 1000*N**6
def frob(y,x,z):
    a=-80*x*y*z-6*N*N*(y+z)
    d=-6*x
    b=40*x*z+3*N*N
    c=40*x*y+3*N*N
    return 10*a*a+10*d*d*N**4+3*N*N*(b*b+c*c)
D=1000*N**6
# floor bounds on D exp(2w) in increments 1/10000 of w. w>=-2. Only need underestimates.
# seed exp(-4)>0.0183156388887
P=10**20
v=P*183156388887//10**13
table=[]
for t in range(-20000,50001):
    table.append(v*D//P)
    v=v*(6*5000**3+6*5000**2+3*5000+1)//(6*5000**3)
def reward(i):
    # lower bound for Q in units 1/(400 N^2)
    m=min(abs(20*i+7*N),abs(20*(i+1)+7*N)) if (20*i+7*N)*(20*(i+1)+7*N)>0 else 0
    return L+(K*(m*m-609*N*N))//(400*N*N)-(bonus if 100*i<70*N or 100*(i+1)>108*N else 0)
disc={i:reward(i) for i in I}
def weight(j,i,z):
    f=max(frob(c,b,a) for c in (j,j+1) for b in (i,i+1) for a in (z,z+1))
    u=bisect_left(table,f)
    if u==len(table):raise ValueError()
    w=(u-20000)*100-disc[i]-disc[j]-disc[z]
    return min(w,0) if i>=0 and j>=0 and z>=0 else w
def main():
    g=prune()
    assert len(g)==35036
    ix={e:k for k,e in enumerate(g)}
    G=[[(ix[z,i],weight(j,i,z)) for z in g[i,j]] for i,j in g]
    H=[0]*len(g)
    for r in range(300):
        A=[max([0]+[H[t]+w for t,w in row]) for row in G]
        if A==H:break
        H=A
    else:raise AssertionError("No potential found")
    assert max(H)==2598742 and sum(map(len,G))==106494
    for u,row in enumerate(G):
        for t,w in row:
            assert H[u]-H[t]>=w
    print('Scale',N,'nodes',len(H),'edges',sum(map(len,G)),'sweeps',r,'max',max(H))
    print('PASS  entropy < 653941/1000000')
if __name__=='__main__':main()
