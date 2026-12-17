from fractions import Fraction as Q
from math import comb, gcd
class Form(tuple):
    def __add__(a,b):
        if type(b) is not Form: return Form((a[0]+b,)+a[1:])
        return Form(i+j for i,j in zip(a,b))
    __radd__=__add__
    def __mul__(a,f):return Form(i*f for i in a)
    __rmul__=__mul__
    def __neg__(a):return a*(-1)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __truediv__(a,f):return a*Q(1,f)
    def val(a,x):return a[0]+sum(i*j for i,j in zip(a[1:],x))

def transform(V,a,b,c,d):
    n=len(V)-1
    return [sum(v*sum(comb(n-i,j)*comb(i,k-j)*a**(n-i-j)*b**j*c**(i-(k-j))*d**(k-j)
                 for j in range(max(0,k-i),min(n-i,k)+1)) for i,v in enumerate(V)) for k in range(n+1)]
def add(U,V,a=1,b=1):return [a*u+b*v for u,v in zip(U,V)]
def mul(U,a):return [u*a for u in U]
def total(U,t=1):return sum(u*t**i for i,u in enumerate(U))

class Problem:
    def __init__(s,N):
        s.N=N
        s.one=Form([1]+[0]*N)
        s.zero=s.one*0
        s.x=[Form(int(i==j) for i in range(-1,N)) for j in range(N)]
        s.conds=[]
        s.eqs=[]
    def pos(s,V,name):
        for j,row in enumerate(V):s.conds.append((name+str(j),row))
    def eq(s,V,name):
        for j,row in enumerate(V):s.eqs.append((name+str(j),row))
    def simplify(s):
        eqs=[row for _,row in s.eqs]
        s.rest=list(range(s.N+1))
        while eqs:
            row=eqs.pop()
            k=next((i for i in s.rest[1:] if row[i]),None)
            if k==None:
                if row[0]:return False
                continue
            s.rest.remove(k)
            row=row/row[k]
            eqs=[e-row*e[k] if e[k] else e for e in eqs]
            s.expr=[e-row*e[k] if e[k] else e for e in s.expr]
        return True
    def solve(s,dbg=False):
        s.expr=[s.one]+s.x
        if not s.simplify():return None
        def reduce(row):
            r=row[0]*s.one+sum((s.expr[i]*v for i,v in enumerate(row) if i and v),s.zero)
            return Form(r[i] for i in s.rest)
        names=[name for name,row in s.conds]+['var'+str(i) for i in range(s.N)]
        rows=[row for name,row in s.conds]+s.x
        M=[]
        s.mapping=[]
        seen=set()
        for i,row in enumerate(rows):
            t=reduce(row)
            if not any(t[1:]):
                if t[0]<0:return None
                continue
            if t in seen:continue
            seen.add(t)
            M.append(t);s.mapping.append(i)
        Z=reduce(s.obj)
        if not M:return (Z[0],[e[0] for e in s.expr[1:]])
        # artificial variable y, each inequality >= -y, start at maximal y
        n=len(Z)-1
        B=list(range(n+1,n+1+len(M)))
        N=list(range(n+1))
        m=len(M)
        T=[list(map(Q,row))+[Q(1)] for row in M]+[list(map(Q,Z))+[Q(0)],[Q(0)]*(n+1)+[Q(1)]]
        def pivot(i,j):
            B[i],N[j-1]=N[j-1],B[i]
            r=T[i];f=r[j];r[j]=Q(-1)
            r=[-v/f for v in r]
            for h,a in enumerate(T):
                if i==h or not a[j]:continue
                g=a[j];a[j]=0
                T[h]=[v+g*w if w else v for v,w in zip(a,r)]
            T[i]=r
        def opt(h):
            for steps in range(5000):
                j=min((j for j in range(1,n+2) if T[h][j]<0 and (h==m+1 or N[j-1]!=n)),key=lambda j:N[j-1],default=0)
                if not j:return
                i=min((i for i in range(m) if T[i][j]<0),key=lambda i:(T[i][0]/-T[i][j],B[i]),default=None)
                if i==None:raise ValueError('unbounded')
                pivot(i,j)
            raise ValueError('iteration limit')
        i=min(range(m),key=lambda i:T[i][0])
        if T[i][0]<0:
            pivot(i,n+1)
            opt(m+1)
            if T[m+1][0]:return None
            if n in B:
                i=B.index(n)
                j=next((j for j in range(1,n+2) if T[i][j]),0)
                if j:pivot(i,j)
        opt(m)
        x=[Q(0)]*s.N
        for i,k in enumerate(B):
            if k<n:x[s.rest[k+1]-1]=T[i][0]
        x=[e.val(x) for e in s.expr[1:]]
        assert all(r.val(x)>=0 for r in rows)
        assert all(not r.val(x) for _,r in s.eqs)
        assert s.obj.val(x)==T[m][0]
        s.dual=[(names[s.mapping[k-n-1]],v) for k,v in zip(N,T[m][1:]) if k>n and v]
        return T[m][0],x

def problem(n,mode):
    # Label A_i, L_i, M_i for input weight i (A_i total code, L_i and M_i deficits of X and Y)
    q=Problem(n*3)
    A=[q.one]+q.x[:n]
    K=lambda U:mul(transform(U,1,8,1,-1),Q(1,3**(n-1)))
    B=add(K(A),A,1,-1)
    L=[q.zero]+q.x[n:n*2]
    M=[q.zero]+q.x[n*2:]
    X=add(A,L,1,-1);Y=add(B,M,1,-1)
    R=K(X);P=mul(K(add(X,Y)),Q(1,9))
    q.eq([A[1],B[0]],'split')
    q.pos(add(A,L,3,-2),'Ak');q.pos(add(B,M,3,-2),'Bk')
    q.pos(P,'P');q.pos(add(R,P,1,-1),'RP')
    if mode=='center':
        q.eq(L,'L');q.eq(M,'M')
    if mode=='shift':
        q.eq(L,'L');q.eq([P[0]],'Pz')
        q.pos(add(B,P,1,-2),'Bp')
    if mode=='other':
        q.eq([R[0],P[0]],'z')
    H=lambda U:transform(U,4,2,1,-1)
    q.pos(H(add(X,Y,4,1)),'even');q.pos(H(add(X,Y,2,-1)),'odd')
    q.pos(H(add(A,B,4,1)),'even0');q.pos(H(add(A,B,2,-1)),'odd0')
    q.obj=total(add(X,Y,8,3),Q(-1,3))
    q.arr=dict(A=A,B=B,X=X,Y=Y,R=R,P=P)
    return q
def show(q,full=False):
    ans=q.solve()
    if ans==None:print('infeasible');return
    obj,x=ans;print(obj,round(float(obj),6),flush=True)
    if full:
        for key,arr in q.arr.items():print(' ',key,*[str(u.val(x)) for u in arr])
        print(' dual',*[k+':'+str(v) for k,v in q.dual])
if __name__=='__main__':
    import sys
    for m in ['center','shift','other']:
        for i in (map(int,sys.argv[1:]) if sys.argv[1:] else range(2,10)):
            print(m,i,end=' ',flush=True)
            show(problem(i,m),bool(sys.argv[1:]))
