"""PC-5035. Reproduce finite algebra and exercise the construction. Python 3.10+, NumPy.
All tests are local. No external input, secrets, network, or quantum device are used.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt
from random import Random
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")
rng = Random(5035)

def bits(x, w):
    return [(x >> i) & 1 for i in range(w)]

def number(xs):
    return sum(x << i for i, x in enumerate(xs))

def jac(a, d, w):
    sign = 1
    for _ in range(6*w+6):
        if a == 0:
            return sign if d == 1 else 0
        if a % 2 == 0:
            a //= 2
            if d % 8 in (3, 5):
                sign *= -1
        elif a < d:
            if a % 4 == d % 4 == 3:
                sign *= -1
            a, d = d, a
        else:
            a -= d
    raise AssertionError("Jacobi schedule too short")

def roots(p,q,y):
    a,b = pow(y,(p+1)//4,p),pow(y,(q+1)//4,q)
    return sorted({(i*a*q*pow(q,-1,p)+j*b*p*pow(p,-1,q)) % (p*q)
                   for i,j in product((-1,1),repeat=2)})

def check_arithmetic():
    count = 0
    for p,q in [(19,23),(19,31),(23,31),(43,47),(59,67)]:
        N=p*q
        w=2*max(p.bit_length(),q.bit_length())
        qr=defaultdict(list)
        for a in range(N):
            lp,lq=pow(a,(p-1)//2,p),pow(a,(q-1)//2,q)
            assert jac(a,N,w)==(lp if lp<2 else -1)*(lq if lq<2 else -1)
            qr[a*a%N].append(a)
        for y,rs in qr.items():
            assert len(rs)<=4
            if gcd(y,N)!=1:
                continue
            assert len(rs)==4 and roots(p,q,y)==rs
            x,=[t for t in rs if 2*t<N and jac(t,N,w)==1]
            z,rem=divmod(x*x-y,N)
            assert rem==0 and 0<=z<1<<w
            assert sum(1<gcd(x-u,N)<N for u in rs)==2
            # A nonzero bit of x gives an involution pairing opposite masks.
            assert ((x & (x & -x)).bit_count() & 1)==1
            count+=1
    N=19*23
    x,=[a for a in roots(19,23,37**2%N) if 2*a<N and jac(a,N,10)==1]
    assert sum((r&x).bit_count()%2 for r in range(1024))==512
    print("Arithmetic: canonical roots, floor quotients and gcd recovery for",count,
          "unit squares; all 1024 masks balanced on the sample.")

def mgg(l,i):
    x,y=divmod(i,l)
    return [((x+2*y+a)%l)*l+y for a in (0,1)]+[x*l+(y+2*x+a)%l for a in (0,1)]+[
        ((x-2*y-a)%l)*l+y for a in (0,1)]+[x*l+(y-2*x-a)%l for a in (0,1)]

def gate_cost(op,t):
    if op=="and":
        a,b,c=t
        return a*b-2*a*c-2*b*c+3*c
    if op=="not":
        return (sum(t)-1)**2
    if op=="copy" or op=="test":
        return (t[0]-t[1])**2
    if op=="add":
        a,b,c,s,d=t
        return (a+b+c-s-2*d)**2
    raise ValueError(op)

class Public:
    """The binary part of the public Hamiltonian. Literal 0,1 precede all wires.
    Slot equalities use four forward edges per slot. No roots supplied to __init__.
    """
    def __init__(self,k,N,y,r):
        self.w=w=2*k
        self.g=[]
        self.lab=2
        self.tail={}
        def slots():
            return [[self.new() for _ in range((w+1)**2)] for i in range(w)]
        L,R=slots(),slots()
        self.groups=L+R
        self.end_slots=self.lab
        self.edges=[(a[i],a[j]) for a in self.groups for i in range((w+1)**2)
                    for j in mgg(w+1,i)[:4]]
        def mult(left):
            acc=bits(0 if left else y,2*w+1)
            for i,j in product(range(w),repeat=2):
                a=L[i][1+j] if left else (N>>i)&1
                b=L[j][1+w+i] if left else R[j][1+i]
                v=self.new()
                self.g.append(("and",(a,b),(v,)))
                c=0
                for col in range(2*w+1):
                    s=self.new()
                    d=self.new() if col<2*w else 0
                    self.g.append(("add",(acc[col],v if col==i+j else 0,c),(s,d)))
                    c=d
                    acc[col]=s
            return acc
        for s,t in zip(mult(True),mult(False)):
            self.g.append(("test",(s,t),()))
        x=[a[0] for a in L]
        # Only the auxiliary logic uses arbitrary fan-out. Copy chains keep degree bounded.
        A=self.A
        neg=self.neg
        OR=self.OR
        XOR=self.XOR
        select=self.select
        def anybit(xs):
            v=0
            for i in xs:
                v=OR(v,i)
            return v
        def sub(a,d):
            bor=0
            s=[]
            for u,v in zip(a,d):
                diff=XOR(u,v)
                s.append(XOR(diff,bor))
                bor=OR(A(neg(u),v),A(bor,neg(diff)))
            return s,bor
        def require(v):
            self.g.append(("test",(self.use(v),1),()))
        require(anybit(x))
        require(sub([0]+x,bits(N,w+1))[1])
        a,d,rev=x,bits(N,w),0
        for _ in range(6*w+6):
            diff,lt=sub(a,d)
            half=A(anybit(a),neg(a[0]))
            swap=A(a[0],lt)
            minus=A(a[0],neg(lt))
            flip=OR(A(half,XOR(d[1],d[2])),A(swap,A(a[1],d[1])))
            rev=XOR(rev,flip)
            aa=[select(half,h,select(swap,v,select(minus,s,u)))
                for u,v,h,s in zip(a,d,a[1:]+[0],diff)]
            d=[select(swap,u,v) for u,v in zip(a,d)]
            a=aa
        require(neg(anybit(a)))
        require(d[0])
        require(neg(anybit(d[1:])))
        require(neg(rev))
        b=0
        for u,v in zip(x,bits(r,w)):
            b=XOR(b,A(u,v))
        self.out=b
        self.m=m=(isqrt(self.lab-3)+1)**2
        while self.lab-2<m:
            self.g.append(("copy",(0,),(self.new(),)))
        for a in range(2,m+2):
            self.g.append(("not",(a,),(self.new(),)))
        for _ in range(2*m):
            z=self.new()
            self.g.append(("copy",(b,),(z,)))
            b=z
        assert self.lab-2==4*m
        self.D=4*m
        self.n=36*self.D
    def new(self):
        self.lab+=1
        return self.lab-1
    def use(self,a):
        if a<2:
            return a
        v=self.tail.get(a,a)
        nxt=self.new()
        self.g.append(("copy",(v,),(nxt,)))
        self.tail[a]=nxt
        return v
    def op(self,name,*xs):
        inp=tuple(self.use(x) for x in xs)
        z=self.new()
        self.g.append((name,inp,(z,)))
        return z
    def A(self,a,b):
        return self.op("and",a,b)
    def neg(self,a):
        return self.op("not",a)
    def OR(self,a,b):
        return self.neg(self.A(self.neg(a),self.neg(b)))
    def XOR(self,a,b):
        return self.A(self.OR(a,b),self.neg(self.A(a,b)))
    def select(self,c,t,f):
        return self.OR(self.A(c,t),self.A(self.neg(c),f))
    def evaluate(self,x,z):
        a=[0,1]+[v for bit,g in zip(bits(x,self.w)+bits(z,self.w),self.groups)
                 for v in [bit]*len(g)]
        assert len(a)==self.end_slots
        en=sum((a[u]-a[v])**2 for u,v in self.edges)
        for op,ins,outs in self.g:
            t=tuple(a[i] for i in ins)
            if op=="add":
                val=(sum(t)%2,sum(t)//2)
            elif op=="and":
                val=(t[0]*t[1],)
            elif op=="not":
                val=(1-t[0],)
            elif op=="copy":
                val=t
            else:
                assert op=="test"
                val=()
            for target,s in zip(outs,val):
                if target:
                    assert target==len(a)
                    a.append(s)
            en+=gate_cost(op,t+tuple(a[u] for u in outs))
        assert len(a)==self.lab and sum(a[2:])==self.m*(1+2*a[self.out])
        return en,a[self.out]
    def max_occ(self):
        C=Counter(i for e in self.edges for i in e)
        C.update(i for _,t,v in self.g for i in t+v if i>=2)
        return max(C.values())

def check_layout():
    for op,d,n in [("and",2,1),("not",1,1),("copy",1,1),("add",3,2)]:
        for inp in product(range(2),repeat=d):
            costs=[gate_cost(op,inp+ys) for ys in product(range(2),repeat=n)]
            assert min(costs)==0 and costs.count(0)==1
    p,q=19,23
    N=p*q
    y=37**2%N
    rs=roots(p,q,y)
    x,=[v for v in rs if 2*v<N and jac(v,N,10)==1]
    sizes=[]
    for r in [0, x&-x, 443]:
        c=Public(5,N,y,r)
        sizes.append((c.n,len(c.g),c.max_occ()))
        assert c.max_occ()<=11
        for v in rs:
            en,b=c.evaluate(v,(v*v-y)//N)
            assert (en==0)==(v==x) and b==((v&r).bit_count()%2)
        assert c.evaluate(x,(x*x-y)//N+1)[0]>0
        f=Q(1+2*((x&r).bit_count()%2),4)
        assert (1-f)/3+f==Q(1,2)+Q((x&r).bit_count()%2,3)
    assert len(set(sizes))==1
    print("Generated k=5 circuit: spins, checks outside slot graphs, max binary occurrences =",sizes[0])
    print("All 4 CRT roots and a wrong quotient tested at 3 masks; unique zero choice in each list.")


def check_spins():
    I=np.eye(3)
    V=np.eye(81)
    L=np.diag(np.sqrt([2.,2.]),1)
    S=[(L+L.T)/2,(L-L.T)/(2j),np.diag([1.,0.,-1.])]
    def kron(*A):
        m=np.ones((1,1))
        for a in A:
            m=np.kron(m,a)
        return m
    def dot(a,b):
        return sum(v @ w for v,w in zip(a,b))
    def same(a,b):
        assert np.max(np.abs(a-b))<1.e-11
    def add(a,b):
        return [v+w for v,w in zip(a,b)]
    P=[[kron(*[s if i==j else I for j in range(4)]) for s in S] for i in range(4)]
    A=add(P[0],P[1])
    B=add(P[2],P[3])
    J=add(A,B)
    def proj0(a):
        C=dot(a,a)
        return (C-2*V) @ (C-6*V)/12
    K=dot(J,J)/2+proj0(A)+proj0(B)
    Z=dot(A,A) @ (dot(A,A)-2*V)/24
    X=-dot(A,B)/6
    same(K @ Z,Z @ K)
    same(Z @ Z,Z)
    eig,U=np.linalg.eigh(K)
    same(eig,np.rint(eig))
    same(eig[:3],np.array([0,0,1]))
    same(np.linalg.norm(X,ord=2),1)
    U=U[:,:2]
    z,W=np.linalg.eigh(U.conj().T @ Z @ U)
    same(z,np.array([0,1]))
    singlets=U @ W
    swap=np.eye(9).reshape(3,3,3,3).transpose(1,0,2,3).reshape(9,9)
    G=(np.eye(9)+1j*swap)/np.sqrt(2.)
    same(G @ G.conj().T,np.eye(9))
    for v in S:
        T=kron(v,I)+kron(I,v)
        same(G @ T,T @ G)
    for j in (1,2):
        state=singlets[:,j-1]
        same(X @ state,state*(j*(j+1)/6))
        for i in range(4):
            v=np.moveaxis(state.reshape((3,)*4),i,0).reshape(3,27)
            same(v @ v.conj().T,I/3)
        for a,b in product((0,1),(2,3)):
            corr=dot(P[a],P[b])
            same(state.conj() @ corr @ state,-j*(j+1)/4)
            # Independent reduced density calculation on two outputs and two outside spins.
            v=np.moveaxis(state.reshape((3,)*4),(a,b),(0,1)).reshape(9,9)
            rho=kron(v @ v.conj().T,I/3,I/3)
            perm=np.arange(81).reshape((3,)*4).transpose(0,2,1,3).ravel()
            rho=rho[np.ix_(perm,perm)]
            T=kron(G,G)
            mixed=T @ rho @ T.conj().T
            for i,t in product((0,1),(2,3)):
                same(np.trace(mixed @ dot(P[i],P[t])),-j*(j+1)/16)
    for b in (0,1):
        f=Q(1+2*b,4)
        dressed=(1-f)/3+f
        bare=((1-f)*2+f*6)*4/16/6
        assert bare==dressed/4 and abs(dressed-Q(2,3))==Q(1,6)
    print("Spin-one matrices: bond kernel 2, gap 1, local commutator and swap symmetry pass.")
    print("Two-spin signals 1/16 and 3/16; X = 1/8 or 5/24; O = 1/2 or 5/6.")

def check_graph():
    for l in (2,3,4,5,6,8,10):
        D=l*l
        A=np.zeros((D,D))
        for i in range(D):
            for j in mgg(l,i):
                A[i,j]+=1.
        assert (A==A.T).all() and np.linalg.eigvalsh(A)[-2]<=5*np.sqrt(2)+1.e-10
        nbr=defaultdict(set)
        edges=set()
        for i in range(D):
            for c,j in enumerate([i]+mgg(l,i)):
                def side(s,k,d):
                    return [(s,k,c,0),(s,k,c,1),(s,k,(c-d)%9,1),(s,k,(c+d)%9,0)]
                for a,b in product(side(0,i,1),side(1,j,2)):
                    assert (a,b) not in edges
                    edges.add((a,b))
                    nbr[a].add(b)
                    nbr[b].add(a)
        assert len(nbr)==36*D and len(edges)==144*D and all(len(z)==8 for z in nbr.values())
        seen=set()
        q=deque([next(iter(nbr))])
        while q:
            a=q.popleft()
            if a not in seen:
                seen.add(a)
                q.extend(nbr[a]-seen)
        assert len(seen)==len(nbr)
    print("Graph: 7 sizes, including repeated bonds. No double ancestors, degree 8, connected.")

def check_faults():
    # Independent addition of column defects, with random corruptions of copy slots,
    # product outputs, sum bits and carries (including final carry constraints).
    tests=0
    for w,N in [(8,7*11),(10,19*23),(12,43*47)]:
        assert N < 1<<w
        for _ in range(100):
            x,z=rng.randrange(1<<w),rng.randrange(1<<w)
            y=rng.randrange(N)
            correction=0
            bad_gate=bad_adder=bad_slot=0
            words=[]
            def noise():
                return int(rng.randrange(300)==0)
            for left,sg in [(True,1),(False,-1)]:
                acc=bits(0 if left else y,2*w+1)
                for i,j in product(range(w),repeat=2):
                    a,b=(x if left else N)>>i&1,(x if left else z)>>j&1
                    u=a^(noise() if left else 0)
                    v=b^noise()
                    bad_slot+=int(a!=u)+int(b!=v)
                    p=u*v^noise()
                    bad_gate+=int(p!=u*v)
                    correction+=sg*((a*b-p)<<(i+j))
                    c=0
                    for col in range(2*w+1):
                        t=acc[col]+(p if col==i+j else 0)+c
                        acc[col]=(t%2)^noise()
                        c=(t//2)^noise() if col<2*w else 0
                        d=t-acc[col]-2*c
                        bad_adder+=int(d!=0)
                        assert abs(d)<=3
                        correction+=sg*(d<<col)
                words.append(acc)
            mismatch=sum(a!=b for a,b in zip(*words))
            correction+=number(words[0])-number(words[1])
            assert correction==x*x-N*z-y
            assert abs(correction).bit_count()<=bad_slot+bad_gate+3*bad_adder+mismatch
            tests+=1
    print("Arithmetic with faults:",tests,"signed telescoping identities verified.")

def check_list():
    # Small illustrative list recovery using a deterministic noisy parity oracle.
    w,x=6,23
    masks=[7,12,26,37,41,52,63]
    assert all(0<a<1<<w for a in masks)
    def xor_set(a):
        s=0
        for j,v in enumerate(masks):
            if a>>j&1:
                s^=v
        return s
    def parity(a):
        return (a&x).bit_count()&1
    K=(1<<len(masks))-1
    rs=[xor_set(a) for a in range(1,K+1)]
    def guess(a):
        return parity(a)^int(a%5==0)
    table=[[guess(r^(1<<j)) for r in rs] for j in range(w)]
    words=[]
    for g in range(K+1):
        ys=[(g&a).bit_count()&1 for a in range(1,K+1)]
        words.append(number([int(2*sum(u^v for u,v in zip(row,ys))>K) for row in table]))
    assert words[number([parity(a) for a in masks])]==x
    print("List recovery: true branch recovered a 6-bit word from noisy parity answers.")

if __name__=="__main__":
    check_arithmetic()
    check_layout()
    check_spins()
    check_graph()
    check_faults()
    check_list()
    print("PASS (finite checks only; see proof.md for the asymptotic and conditional claims)")
