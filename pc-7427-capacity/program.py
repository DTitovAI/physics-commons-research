"""Exact small-table implementation of (11). Only Python standard library."""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod

def solve(W,e):
    """Return primal optimum and arrays with exact primal and dual checks."""
    a,b=len(W),len(W[0])
    W=[[F(x) for x in w] for w in W]
    assert all(len(w)==b and min(w)>=0 and sum(w)==1 for w in W)
    e=F(e)
    assert 0<=e<1
    d=a+a*b
    A=[]
    B=[]
    def idx(i,j):
        return a+i*b+j
    for i in range(a):
        for j in range(b):
            r=[0]*d
            r[idx(i,j)]=1
            r[i]=-1
            A.append(r)
            B.append(0)
    for j in range(b):
        r=[0]*d
        for i in range(a):
            r[idx(i,j)]=1
        A.append(r)
        B.append(1)
    A.append([1-e]*a+[-x for w in W for x in w])
    B.append(0)
    c=[1]*a+[0]*(d-a)
    # Zero solution is feasible. Slack basis and Bland's rule.
    m=len(A)
    t=[list(map(F,r+[int(i==j) for j in range(m)]+[B[i]])) for i,r in enumerate(A)]
    t.append([F(-x) for x in c]+[F(0)]*(m+1))
    basis=list(range(d,d+m))
    while True:
        enter=next((h for h in range(d+m) if t[m][h]<0),None)
        if enter is None:
            break
        _,_,k=min((t[i][-1]/t[i][enter],basis[i],i) for i in range(m) if t[i][enter]>0)
        row=t[k]
        den=row[enter]
        t[k]=[x/den for x in row]
        for i in range(m+1):
            f=t[i][enter]
            if i!=k and f:
                t[i]=[x-f*y for x,y in zip(t[i],t[k])]
        basis[k]=enter
    z=[F(0)]*(d+m)
    for i,j in enumerate(basis):
        z[j]=t[i][-1]
    x=z[:d]
    dual=t[m][d:-1]
    obj=t[m][-1]
    def dot(r,y):
        return sum(a*b for a,b in zip(r,y))
    assert min(x)>=0 and min(dual)>=0
    assert all(dot(r,x)<=v for r,v in zip(A,B))
    assert all(dot(col,dual)>=v for col,v in zip(zip(*A),c))
    assert obj==dot(c,x)==dot(B,dual)
    R=[[x[idx(i,j)] for j in range(b)] for i in range(a)]
    return obj,x[:a],R

def best(W,k):
    """Ordinary code by exhaustion, including repetitions implicitly."""
    return max(sum(max(W[i][j] for i in codes) for j in range(len(W[0])))/F(k)
               for codes in combinations(range(len(W)),min(k,len(W))))

def rounded(W,u,R,k):
    """Exact ensemble mean success of the test decoder. Count rejection as error."""
    L=sum(u)
    I=[i for i,v in enumerate(u) if v]
    b=len(W[0])
    success=F(0)
    for word in product(I,repeat=k):
        q=prod(u[i]/L for i in word)
        for j in range(b):
            survive=F(1)
            for i in word:
                prob=R[i][j]/u[i]
                success+=q*survive*prob*W[i][j]/k
                survive*=1-prob
    return success

def checks():
    from random import Random
    rng=Random(7427)
    def randrow(b):
        w=[rng.randrange(1,16) for j in range(b)]
        return [F(x,sum(w)) for x in w]
    I=[[F(i==j) for j in range(4)] for i in range(4)]
    cut=[[F(int(i!=j),2) for j in range(3)] for i in range(3)]
    assert solve(I,0)[0]==4
    assert solve(cut,0)[0]==F(3,2) and best(cut,2)==F(3,4)
    flat=[[F(1,3)]*3]*4
    assert solve(flat,F(1,4))[0]==F(4,3)
    count=0
    for W in [I,cut,flat]+[[randrow(4) for _ in range(4)] for _ in range(11)]:
        for e in [F(0),F(1,10),F(1,3),F(1,2)]:
            L,u,R=solve(W,e)
            p=[w/L for w in u]
            q=[sum(pi*a for pi,a in zip(p,col)) for col in zip(*W)]
            delta=F(1,7)
            t=delta*L
            good=[[bool(qj and x>=t*qj) for qj,x in zip(q,w)] for w in W]
            mass=sum(pi*sum(a*b for a,b in zip(w,g)) for pi,w,g in zip(p,W,good))
            assert mass>=1-e-delta
            for g in zip(*good):
                assert t*sum(pi*x for pi,x in zip(p,g))<=1
            for k in range(1,5):
                ok=best(W,k)
                if ok>=1-e:
                    assert L>=k
                success=rounded(W,u,R,k)
                assert 1-e-F(k-1)/L<=success<=ok
                count+=1
    print('LP exact primal/dual, exhaustive and random test comparisons',count)
    print('Three-input exclusion channel at zero error: LP 3/2, ordinary size 1')
    # Continuous deletion simulated by a finite hidden symbol alphabet.
    hidden=[[[F(1,3),F(1,6)],[F(1,4),F(1,4)]],
            [[F(1,8),F(3,8)],[F(1,5),F(3,10)]]]
    marginal=[[sum(row) for row in m] for m in hidden]
    for pattern in product(range(2),repeat=4):
        scores=[]
        s=F()
        for i,law in enumerate(hidden):
            v=[]
            for y,row in enumerate(law):
                s+=sum(x for j,x in enumerate(row) if pattern[2*y+j]==i)/2
                v.append(min(1,F(3,4)*sum(pattern[2*y+j]==i for j in range(2))))
            scores.append(v)
        assert all(sum(x)<=F(3,2) for x in zip(*scores))
        assert sum(sum(x*y for x,y in zip(row,sc)) for row,sc in zip(marginal,scores))/2>=s
        assert solve(marginal,1-s)[0]>=2/F(3,2)
    print('Threshold ratios and information spectrum',count//4)
    print('Finite omitted-coordinate checks',16)
    assert 1002**100 < 2**997 and 10002**100 < 2**1329
    print('Energy converse thresholds below 9.97 and 13.29 bits')

if __name__=='__main__':
    assert __debug__
    checks()
