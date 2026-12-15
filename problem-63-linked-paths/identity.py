"""Exact polynomial checks for four-terminal multiplication and the two piece types."""
from itertools import combinations,product
from math import prod
from flint import fmpq_mpoly_ctx, fmpq
if not __debug__: raise SystemExit("assertions required")
def merge(n,edges):
    a=list(range(n))
    for i,j in edges:
        u,v=a[i],a[j]
        if u==v:return None
        a=[min(u,v) if r in (u,v) else r for r in a]
    return tuple(a[:4])
def key(edges):return merge(4,edges)
one=key([])
pairs=list(combinations(range(4),2))
triples=[list(combinations([j for j in range(4) if j!=i],2))[:2] for i in range(4)]
match=[[(0,j),tuple(i for i in (1,2,3) if i!=j)] for j in (1,2,3)]
E=[key([e]) for e in pairs]
T=[key(t) for t in triples]
R=[key(t) for t in match]
J=key([(0,1),(1,2),(2,3)])
words={key(v):v for v in [[]]+[[p] for p in pairs]+triples+match+[[(0,1),(1,2),(2,3)]]}
assert len(words)==15
table={(x,y):key(u+v) for x,u in words.items() for y,v in words.items()}
def mult(P,Q):
    z={}
    for x,a in P.items():
        for y,b in Q.items():
            j=table[x,y]
            if j is not None:z[j]=z.get(j,0)+a*b
    return z
def logexp(P,sgn): # exp(P) or log(1+P)
    A=mult(P,P)
    B=mult(P,A)
    return {i:P.get(i,0)+sgn*fmpq(1,2)*A.get(i,0)+
            fmpq(1,6 if sgn==1 else 3)*B.get(i,0)+int(i==one and sgn==1) for i in words}
def data(Y):
    cross=[Y[E[i]] for i in [1,2,3,4]]
    l,r,s=[Y[x] for x in R]
    G=[Y[x]+(r+s)/2 for x in T]
    return cross,G,r+s-2*l,r-s,Y[J]+l-r-s
def moment(Q,G,H,h,x,y):
    a,b,c,d=Q
    i,j,k,l=G
    return (a*(1-x)**2*(1-y)**2+b*(1-x)**2*y*y+c*x*x*(1-y)**2+d*x*x*y*y
            -i*x*x-j*(1-x)**2-k*y*y-l*(1-y)**2+(H+h*(2*x-1)*(2*y-1))/2)
def global_identity():
    V=fmpq_mpoly_ctx.get('e a b c d f i j k l u v w z'.split()).gens()
    Y=dict(zip(E+T+R+[J],V))
    P=logexp(Y,1)
    S=lambda *e:sum(mult(P,{key(list(e)):1}).values())
    Q,G,H,h,K=data(Y)
    a,b,c,d=Q
    M=sum(Q)
    X=a+b
    Y=a+c
    lhs=S((0,1))*S((2,3))-S()*S((0,1),(2,3))
    assert S((0,1),(2,3))==1+M
    # Clear M^3 in the moment identity.
    W=(a*(M-X)**2*(M-Y)**2+b*(M-X)**2*Y**2+c*X**2*(M-Y)**2+d*X**2*Y**2
       -(G[0]*X**2+G[1]*(M-X)**2+G[2]*Y**2+G[3]*(M-Y)**2)*M**2
       +(H*M**2+h*(2*X-M)*(2*Y-M))*M**2/2)
    U=X*(M-X)-M*(G[2]+G[3])
    V=Y*(M-Y)-M*(G[0]+G[1])
    B=a*d-b*c
    rhs=U*V*M+(1+M)*(W+(2+M)*B**2*M+2*h*B*M**2-K*M**3)
    assert lhs*M**3==rhs
    print("14 formal log coordinates, cleared global identity OK")
def separated():
    m,p,q,u,v,x,y=fmpq_mpoly_ctx.get('m p q u v x y'.split()).gens()
    L=dict(zip(E,[-m*u,m*p*q,m*p*(1-q),m*(1-p)*q,m*(1-p)*(1-q),-m*v]))
    L.update(zip(T,[m*v*(1-p),m*v*p,m*u*(1-q),m*u*q]))
    L[R[0]]=-m*u*v
    L[J]=m*u*v
    Q,G,H,h,K=data(logexp(L,-1))
    U=p*(1-p)-u
    V=q*(1-q)-v
    assert h==0 and K==2*m**2*(1+m)*U*V
    assert m*p*(1-p)-G[2]-G[3]==m*(1+m)*U
    assert m*q*(1-q)-G[0]-G[1]==m*(1+m)*V
    assert moment(Q,G,H,h,x,y)==m*((x-p)**2*(y-q)**2+
        (1+m)*(U*(y-q)**2+V*(x-p)**2+U*V))
    print("separated network, all correction terms OK")
def linked():
    a,b,c,d,t,x,y=fmpq_mpoly_ctx.get('a b c d t x y'.split()).gens()
    g=[(0,4),(1,5),(2,4),(3,5),(4,5)]
    wt=[a,b,c,d,t]
    P={r:0 for r in words}
    for j in range(32):
        I=[i for i in range(5) if j>>i&1]
        P[merge(6,[g[i] for i in I])]+=prod(wt[i] for i in I)
    A=1+a+c
    B=1+b+d
    D=A*B+t*(A+B-1)
    assert P.pop(one)==D
    # Log of P / D multiplied by D^rank per partition
    log=logexp({i:v*D**(len(words[i])-1) for i,v in P.items()},-1)
    Q,G,H,h,K=data(log)
    # The rank-two part of kappa must also be scaled to D cubed.
    K+=(D-1)*(log[R[0]]-log[R[1]]-log[R[2]])
    W=a*b*c*d
    assert Q==[a*c*(B+t),a*d*t,b*c*t,b*d*(A+t)]
    assert H==h==-W*t and K==2*W*t*(A+t)*(B+t)
    assert G==[t*b*c*d*(1+c+t)+W*t/2,t*a*c*d*(1+d+t)+W*t/2,
               t*a*b*d*(1+a+t)+W*t/2,t*a*b*c*(1+b+t)+W*t/2]
    from certificate import matrix
    S=matrix(a,b,c,d,t)
    z=[(1-x)*(1-y),(1-x)*y,x*(1-y),x*y]
    lhs=moment([i*D for i in Q],G,H,h,x,y)
    assert lhs==sum(z[i]*S[i][j]*z[j] for i,j in product(range(4),repeat=2))
    print("32 edge subsets, log entries and biquadratic matrix OK")
if __name__=='__main__':
    global_identity()
    separated()
    linked()
