"""Small exhaustive and sampling checks for PC-13823. Floating point with slack, not a proof."""
from cmath import exp
from itertools import product
from math import pi, sqrt, prod
from random import Random

if not __debug__:
    raise RuntimeError("enable assertions")
rng=Random(6954)
I=((1,0),(0,1))
X=((0,1),(1,0))
Z=((1,0),(0,-1))
H=tuple(tuple(a/sqrt(2) for a in row) for row in ((1,1),(1,-1)))
basis={'z':I,'x':H}

def mult(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*B)) for row in A)
def adj(A):
    return tuple(tuple(x.conjugate() for x in row) for row in zip(*A))
def diag(a,b):
    return ((a,0),(0,b))
def rot(t,axis):
    R=basis[axis]
    return mult(mult(R,diag(exp(1j*t),exp(-1j*t))),adj(R))
def normtrace(A):
    return (A[0][0]+A[1][1])/2
def absolute(A):
    return tuple(tuple(abs(x) if abs(x)>1e-12 else 0 for x in row) for row in A)

# A two-site gate is (i,j,axis_i,axis_j,phase table).
# A local gate is (i,2 by 2 unitary).
def cz(i,j,a,b):
    return (i,j,a,b,((1,1),(1,-1)))
def side(g,i):
    a,b,x,y,D=g
    if a==i:return b,x,y,D
    assert b==i
    return a,y,x,tuple(zip(*D))
def condition(g,i,t):
    b,x,y,D=side(g,i)
    B=basis[y]
    return b,mult(mult(B,diag(*D[t])),adj(B))
def eliminate(gs,i,word):
    out=[]
    it=iter(word)
    for g in gs:
        if len(g)==2:
            if g[0]!=i:out.append(g)
        elif i in g[:2]:out.append(condition(g,i,next(it)))
        else:out.append(g)
    return out

def dense(n,gs):
    # Direct trace by unit vector propagation. Apply full tensor product basis changes.
    def one(v,i,M):
        for k in range(2**n):
            if (k>>i)&1:continue
            l=k+(1<<i)
            v[k],v[l]=M[0][0]*v[k]+M[0][1]*v[l],M[1][0]*v[k]+M[1][1]*v[l]
    ans=0j
    for k in range(2**n):
        v=[0j]*2**n
        v[k]=1
        for g in gs:
            if len(g)==2:one(v,*g)
            else:
                i,j,a,b,D=g
                one(v,i,adj(basis[a]))
                one(v,j,adj(basis[b]))
                for x in range(2**n):
                    v[x]*=D[(x>>i)&1][(x>>j)&1]
                one(v,i,basis[a])
                one(v,j,basis[b])
        ans+=v[k]
    return ans/2**n

def gaps(gs,i):
    L=I
    before=None
    T=[]
    for g in gs:
        if len(g)==2:
            if g[0]==i:L=mult(g[1],L)
        elif i in g[:2]:
            B=basis[side(g,i)[1]]
            if before is None:
                before=L
                first=B
            else:T.append(mult(mult(adj(B),L),prev))
            L=I
            prev=B
    if before is None:return [],normtrace(L)
    T.append(mult(mult(adj(first),before),mult(L,prev)))
    return T,None

def dp(T):
    # suffix[j][last][current] sums absolute paths ending at last
    U=[absolute(a) for a in T]
    suffix=[I for _ in range(len(T)+1)]
    for j in reversed(range(len(T))):suffix[j]=mult(suffix[j+1],U[j])
    return U,suffix,normtrace(suffix[0])
def cost(T):
    return sum(min(absolute(t)[0])>0 for t in T)
def choose(gs,J):
    pool=[]
    for i in sorted(J):
        T,scalar=gaps(gs,i)
        pool.append((cost(T) if T else -1,i,T,scalar))
    return min(pool)

def paths(T):
    # Enumerate only nonzero paths. Test both the transfer product and the probability law.
    U,S,m=dp(T)
    assert m<=2**(max(0,cost(T)-2)/2)+1e-9
    def go(w,a,p):
        j=len(w)-1
        s,t=w[0],w[-1]
        if j==len(T):
            assert s==t and abs(abs(a)/2-m*p)<1e-9
            yield w[:-1],a/2,p
            return
        for u in range(2):
            h=U[j][u][t]*S[j+1][s][u]
            if h>0:yield from go(w+(u,),a*T[j][u][t],p*h/S[j][s][t])
    if m:
        for s in range(2):
            if S[0][s][s]>0:yield from go((s,),1,S[0][s][s]/(2*m))

def audit(gs,J,weight=1,cap=float('inf')):
    if not J:return 1,1,0
    q,i,T,v=choose(gs,J)
    if not T:
        a,e,b=audit(eliminate(gs,i,()),J-{i},weight*abs(v),cap)
        return v*a,abs(v)**2*e,abs(v)*b
    m=dp(T)[-1]
    if m*weight>cap:return 0,0,1
    a,e,b,p=0j,0,0,0
    for w,h,z in paths(T):
        x,y,d=audit(eliminate(gs,i,w),J-{i},weight*m,cap)
        p+=z
        a+=h*x
        e+=z*m*m*y
        b+=abs(h)*d
    assert abs(p-(1 if m else 0))<1e-9
    return a,e,b

def sample(T):
    U,S,m=dp(T)
    if not m:return 0
    s=int(rng.random()*2*m>=S[0][0][0])
    t=s
    h=m
    for j,A in enumerate(T):
        u=int(rng.random()*S[j][s][t]>=U[j][0][t]*S[j+1][s][0])
        h*=A[u][t]/U[j][u][t]
        t=u
    assert s==t
    return h

def lattice(k,rounds):
    gates=[(0,diag(1,exp(0.37j)))]
    for _ in range(rounds):
        for b in range(1,k+1):gates.append((0,b,'z','x',((1,1),(exp(.2j),exp(-.2j)))))
        for c in range(k+1,2*k+1):gates.append((0,c,'z','z',((exp(.29j),exp(-.29j)),(1,1))))
        for b,c in product(range(1,k+1),range(k+1,2*k+1)):
            gates.append((b,c,'z','x',((exp(.13j),exp(-.13j)),(exp(-.13j),exp(.13j)))))
    return gates

def test(n,gates,label):
    truth=dense(n,gates)
    t,e,b=audit(gates,set(range(n)))
    assert b==0 and abs(truth-t)<1e-9
    v,_,u=audit(gates,set(range(n)),cap=1.01)
    assert abs(v-truth)<=u+1e-9
    print(label,'trace %.7f %+.7fi'%(truth.real,truth.imag),'E|Z|^2 %.7f'%e,'stop mass %.7f'%u)
    return truth,e,u

m=[cz(0,1,'z','x'),(0,2,'z','z',((1,-1),(exp(1j*pi/4),)*2)),cz(1,2,'z','x')]
for j in range(4):
    v,e,u=test(3,m[:j],'Mansell prefix '+str(j))
    if j==3:assert abs(v)<1e-9
g=lattice(2,3)
assert [cost(gaps(g,i)[0]) for i in range(5)]==[0,6,6,6,6]
for s in [0,1]:
    v=eliminate(g,0,[s]*12)
    print('switch',s,'remaining mixing counts',[cost(gaps(v,i)[0]) for i in range(1,5)])
    assert choose(v,set(range(1,5)))[1]==[1,3][s]
v,e,u=test(5,g,'three rounds')
assert abs(v.imag)>.01 and e<=1+1e-9 and u==0
for k in (1,2,3):
    gates=[cz(2*i,2*i+1,a,a) for i in range(k) for a in 'zxzx' for _ in range(2)]
    v,e,u=test(2*k,gates,'cancelled pairs '+str(k))
    assert abs(v-1)<1e-9 and abs(e-4**k)<1e-8 and u>.99
# Nontrivial closed path with unequal overlap moduli.
T=[rot(.63,'x'),H,rot(.26,'x'),H,diag(1,1j)]
P=I
for M in T:P=mult(M,P)
truth=normtrace(P)
n=20000
value=sum(sample(T) for _ in range(n))/n
print('one-wire sampling error %.7f'%abs(value-truth))
assert abs(value-truth)<.04
for i in range(35):
    g=[]
    for _ in range(8):
        a,b=rng.sample(range(3),2)
        g+=[(a,rot(rng.random(),rng.choice('xz'))),cz(a,b,rng.choice('xz'),rng.choice('xz'))]
    t=dense(3,g)
    a,e,u=audit(g,set(range(3)))
    assert abs(t-a)<1e-9 and u==0
    for cap in (1.01,1.3,1.8):
        a,e,u=audit(g,set(range(3)),cap=cap)
        assert abs(t-a)<=u+1e-9
print('35 dense comparisons and 105 stopped runs passed')
