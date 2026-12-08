"""Construct the two-threshold family. Full matrices are only for small examples.
The reduction never needs a factor. The standard library and NumPy suffice here.
"""
import numpy as np

class CSP:
    def __init__(self):
        self.size=[]
        self.rules={}
    def var(self,count=2):
        self.size.append(count)
        return len(self.size)-1
    def allow(self,i,j,relation):
        assert i!=j
        if i>j:
            i,j=j,i
            relation={(b,a) for a,b in relation}
        relation=set(relation)
        if (i,j) in self.rules:
            relation &= self.rules[i,j]
        self.rules[i,j]=relation
    def good(self,z):
        return (len(z)==len(self.size) and all(0<=v<k for v,k in zip(z,self.size))
                and all((z[i],z[j]) in a for (i,j),a in self.rules.items()))

def one_edge(csp,select,markers=()):
    """Select by deleting real values: select[i] is the allowed subset.
    Return an integer distance matrix, thresholds, and queried degree.
    Index 0 inside each color is the auxiliary vertex, real values start at 1.
    """
    k=len(csp.size)
    assert k>=2
    start=np.cumsum([0]+[d+1 for d in csp.size])
    m=int(start[-1])
    sub=[int(start[i]+v) for i,t in enumerate(csp.size)
         for v in range(t+1) if not v or i not in select or v-1 in select[i]]
    assert sub[0]==0
    a,b,c,r,s,u,v=range(m,m+7)
    dup=[0]+list(range(m+7,m+7+len(sub)-1))
    core=m+7+len(sub)-1
    n=core+sum(range(1,len(markers)+1))
    base=10*n
    # Edges have distance base, nonedges base+2, and only (a,b) has base+1.
    D=np.full((n,n),base+2,dtype=np.int32)
    def join(X,Y):
        D[np.ix_(X,Y)]=base
        D[np.ix_(Y,X)]=base
    D[:m,:m]=base
    for i in range(k):D[start[i]:start[i+1],start[i]:start[i+1]]=base+2
    for (i,j),rel in csp.rules.items():
        for x in range(csp.size[i]):
            for y in range(csp.size[j]):
                if (x,y) not in rel:
                    h,l=start[i]+1+x,start[j]+1+y
                    D[h,l]=D[l,h]=base+2
    D[np.ix_(dup,dup)]=D[np.ix_(sub,sub)]
    join([r,s],range(m))
    join([a,c],list(range(m))+[r,s])
    join([b],sub+[r,s,c])
    join([a,u,v,b],dup)
    for x,y in [(a,u),(u,v),(v,b)]:D[x,y]=D[y,x]=base
    D[a,b]=D[b,a]=base+1
    nxt=core
    for length,(i,z) in enumerate(markers,1):
        last=int(start[i])+1+z
        for _ in range(length):
            D[last,nxt]=D[nxt,last]=base
            last=nxt
            nxt+=1
    assert nxt==n
    np.fill_diagonal(D,0)
    return D,base,base+1,k+1

class Circuit(CSP):
    def __init__(self):
        super().__init__()
        self.fixed={}
        self.gates=[]
        self.pins=[]
    def fix(self,wire,val,tag=False):
        pin=self.var(1)
        self.allow(wire,pin,[(val,0)])
        self.fixed[pin]=0
        if tag:self.pins.extend([(wire,1),(pin,0)])
    def gate(self,op,a,b):
        # Gate values 0..3 correspond to input pairs 00,01,10,11.
        w=self.var()
        g=self.var(4)
        table=[int(op(t//2,t%2)) for t in range(4)]
        self.allow(g,a,[(t,t//2) for t in range(4)])
        self.allow(g,b,[(t,t%2) for t in range(4)])
        self.allow(g,w,[(t,table[t]) for t in range(4)])
        self.gates.append((g,w,a,b,table))
        return w
    def AND(self,a,b):return self.gate(lambda x,y:x&y,a,b)
    def XOR(self,a,b):return self.gate(lambda x,y:x^y,a,b)
    def OR(self,a,b):return self.gate(lambda x,y:x|y,a,b)
    def lt(self,A,B):
        r=self.zero
        for x,y in zip(A,B):
            # Process bits least significant first. A difference overrides r.
            r=self.OR(self.AND(self.XOR(x,self.one),y),
                      self.AND(self.XOR(self.XOR(x,y),self.one),r))
        return r
    def add(self,A,B):
        carry=self.zero
        out=[]
        for x,y in zip(A,B):
            z=self.XOR(x,y)
            out.append(self.XOR(z,carry))
            carry=self.OR(self.AND(x,y), self.AND(z,carry))
        return out
    def evaluate(self,a,b,t=0):
        z=[0]*len(self.size)
        for i,v in self.fixed.items():z[i]=v
        for w,h in [(self.A,a),(self.B,b),(self.T,t)]:
            for i,v in enumerate(w):z[v]=(h>>i)&1
        for g,w,x,y,table in self.gates:
            z[g]=2*z[x]+z[y]
            z[w]=table[z[g]]
        return z

def arithmetic(h,bit=None):
    """h is promised to be a product of two distinct primes.
    bit=None: the persistent rank returns the smaller factor.
    bit=j: both Betti numbers are one and the rank returns bit j of it.
    """
    m=h.bit_length()
    C=Circuit()
    C.zero=C.var()
    C.one=C.var()
    C.fix(C.zero,0)
    C.fix(C.one,1)
    C.fixed.update({C.zero:0,C.one:1})
    C.A=[C.var() for _ in range(m)]
    C.B=[C.var() for _ in range(m)]
    product=[C.zero]*(2*m)
    for j,y in enumerate(C.B):
        row=[C.zero]*j+[C.AND(x,y) for x in C.A]+[C.zero]*(m-j)
        product=C.add(product,row)
    for j,w in enumerate(product):C.fix(w,(h>>j)&1,j<m)
    C.fix(C.lt([C.one]+[C.zero]*(m-1),C.A),1)
    C.fix(C.lt(C.A,C.B),1)
    if bit is None:
        C.T=[C.var() for _ in range(m)]
        output=C.lt(C.T,C.A)
    else:
        assert 0<=bit<m
        C.T=[]
        output=C.zero
        for j,w in enumerate(C.A):
            flag=C.var()
            C.fixed[flag]=int(j==bit)
            C.fix(flag,int(j==bit),True)
            output=C.OR(output,C.AND(w,flag))
    C.output=output
    return C

def cloud(h,bit=None):
    C=arithmetic(h,bit)
    return one_edge(C,{C.output:{0}},C.pins)

def read_public_input(D,r,bit_mode=False):
    # Only the unordered matrix and the threshold are needed. The only leaves
    # are ends of the pendant paths. Every core vertex has degree at least 2.
    degree=(D<=r).sum(axis=1)-1
    ends={}
    for i in np.flatnonzero(degree==1):
        prev=-1
        v=int(i)
        length=0
        while degree[v]<=2:
            nxt=[a for a in np.flatnonzero(D[v]<=r) if a!=v and a!=prev]
            assert len(nxt)==1
            prev,v=v,nxt[0]
            length+=1
        assert length not in ends
        ends[length]=v
    bits=[int(D[ends[j],ends[j+1]]<=r) for j in range(1,len(ends)+1,2)]
    n=len(bits)//(2 if bit_mode else 1)
    h=sum(b<<j for j,b in enumerate(bits[:n]))
    if bit_mode:
        assert sum(bits[n:])==1
        return h,bits[n:].index(1)
    return h,None
