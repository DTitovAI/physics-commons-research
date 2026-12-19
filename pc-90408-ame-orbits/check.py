"""Exact checks for the small graphs in PC-90408. Run with assertions enabled."""
from collections import Counter
from itertools import product,combinations,permutations
def rank(A,p):
    a=[r[:] for r in A];t=0
    for k in range(len(a[0])):
        i=next((j for j in range(t,len(a)) if a[j][k]%p),None)
        if i is None:continue
        a[i],a[t]=a[t],a[i]
        u=pow(a[t][k]%p,-1,p)
        for j in range(t+1,len(a)):
            m=a[j][k]*u%p
            if m:
                for h in range(k,len(a[0])):a[j][h]=(a[j][h]-m*a[t][h])%p
        t+=1
    return t
def cmat(row):return [[int(row[j-i]) for j in range(len(row))]for i in range(len(row))]
def words(A):
 n=len(A)
 for t in product(range(3),repeat=n):
    yield tuple((x,sum(y*z for y,z in zip(t,r))%3) for x,r in zip(t,A))
def scalar(x,y):return (x[0]*y[1]-x[1]*y[0])%3
def cline(x):return min(x,tuple(-z%3 for z in x))
def act(M,x):a,b,c,d=M;return (a*x[0]+b*x[1])%3,(c*x[0]+d*x[1])%3
J=[M for M in product(range(3),repeat=4) if (M[0]*M[3]-M[1]*M[2])%3==1 and M<tuple(-x%3 for x in M)]
def index(row):
 A=cmat(row)
 return {frozenset(i for i,x in enumerate(w) if any(x)):w for w in words(A) if sum(bool(any(x))for x in w)==4}
def candidates(T,U):
 cnt=0;works=0
 for p in permutations(range(7)):
    M=[];regions={}
    for i in range(7):
        images={}
        for S,w in T.items():
            if i not in S:continue
            D=regions.setdefault(S,U[frozenset(p[j]for j in S)])
            x=cline(w[i]);y=cline(D[p[i]])
            if images.setdefault(x,y)!=y:break
        else:
            O=[m for m in J if all(cline(act(m,k))==v for k,v in images.items())]
            if O:
                assert len(O)==1
                M.append(O[0]);continue
        break
    else:
        cnt+=1; assert all((p[j]-p[0]-j*(p[1]-p[0]))%7==0 for j in range(7))
        signs={0:1}
        for S,w in T.items():
            if 0 not in S:continue
            s={i:(1 if act(M[i],w[i])==regions[S][p[i]] else -1)for i in S}
            for i in S:signs[i]=s[i]*s[0]
        def test(S,w):
            s={i:(1 if act(M[i],w[i])==regions[S][p[i]] else -1)for i in S}
            return len(set(signs[i]*s[i] for i in S))==1
        if all(test(S,w) for S,w in T.items()):works+=1
 return cnt,works
def graph(n):
    if n==5: return cmat('0011110'),[(3,4,0,1,2,2,3)]
    return [list(map(int,x))for x in ('0110222','1021033','1200130','0100231','2012023','2333202','2301320')],[(2,0,3,0,3,0,3),(1,1,2,1,0,3,2)]
def check(q):
 A,gens=graph(q)
 assert all(A[i][j]==A[j][i] for i in range(7)for j in range(7))
 p=5 if q==5 else 2
 add=lambda a,b:a^b if q==4 else (a+b)%q
 def sm(seq):
    a=0
    for t in seq:a=add(a,t)
    return a
 def mul(a,b):
    if q==5:return a*b%5
    if not a*b:return 0
    return (1,2,3)[(a+b-2)%3]
 def dot(x,y):return sm(mul(a,b)for a,b in zip(x,y))
 def tr(x):return x if q==5 else int(x>=2)
 HS={tuple(dot(c,x) for x in zip(*gens)) for c in product(range(p),repeat=len(gens))}
 num=0
 for S in combinations(range(7),3):
    J=[i for i in range(7)if i not in S]
    diffset={tuple(h[i]for i in J)for h in HS}
    for t in product(range(q),repeat=3):
        if not any(t):continue
        d=[0]*7
        for j,x in zip(S,t):d[j]=x
        v=tuple(dot(A[i],d)for i in J)
        assert any(v)
        if v in diffset:
            num+=1
            assert not any(tr(dot(d,g))for g in gens)
 for g in HS:
    if not any(g):continue
    for j in range(7):
        assert all(any(g[i]!=mul(a,A[j][i]) for i in range(7) if i!=j)for a in range(q))
 return len(HS),num

def cuts(G,p):
    n=len(G)
    assert all(G[i][i]==0 for i in range(n)) and list(zip(*G))==list(map(tuple,G))
    cnt=0
    for S in combinations(range(n),n//2):
        assert rank([[G[j][i] for i in S] for j in range(n) if j not in S],p)==len(S)
        cnt+=1
    return cnt

def signatures(G,p):
    n=len(G)
    data={}
    small=set()
    for S in combinations(range(n),3):
        for a in product(range(p),repeat=3):
            base=[-sum(G[j][i]*x for i,x in zip(S,a)) for j in range(n)]
            for b in product(range(p),repeat=3):
                v=base[:]
                for i,x in zip(S,b):
                    v[i]+=x
                c=tuple(x%p for x in v)
                h=sum(x*c[i] for x,i in zip(a,S))%p
                data.setdefault(c,set()).add(h)
                if sum(bool(x or y) for x,y in zip(a,b))<=1:
                    small.add(c)
    assert len(data)==p**n
    assert small=={c for c in data if len(data[c])==1}
    return [sum(len(d)==k for d in data.values()) for k in range(1,p+1)]

def labeling(rows):
    groups=['124 356','136 145 146 235 236 245','126 135 156 234 246 345','123 125 134 256 346 456']
    target=[[(1,1),(0,1),(1,2),(1,0)],[(1,2),(1,1),(1,0),(0,1)]]
    assert all(cline(act((0,1,1,1),x))==y for x,y in zip(*target))
    for t,r in enumerate(rows):
        G=cmat(r)
        T=index(r)
        assert len(T)==35
        assert rank([[a for x in w for a in x] for w in T.values()],3)==7
        for g,l in zip(groups,target[t]):
            for key in g.split():
                S=frozenset(map(int,'0'+key))
                assert cline(T[S][0])==l
        m=2-t
        for i,j in product(range(7),repeat=2):
            lhs=sum(G[i][3*k%7]*G[k][j] for k in range(7))
            rhs=2*int(i==3*j%7)+m*G[5*i%7][j]
            assert (lhs-rhs)%3==0
        for s in rows:
            z=candidates(T,index(s))
            assert z==((42,42) if r==s else (0,0))
            print('Permutation tests',r,s,'projective and signed',z)
    print('Labeled stabilizer classes at (7,3)',2*5040//42)

def det3(A):
    (a,b,c),(d,e,f),(g,h,i)=A
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def binary_odd():
    rows=['1011100','1110010','0111001']
    D={tuple((t+sum(x*int(r[i]) for x,r in zip(u,rows)))%2 for i in range(7)):t
       for u in product(range(2),repeat=3) for t in range(2)}
    assert len(D)==16 and min(sum(z) for z in D if any(z))==3
    assert {tuple(i for i,v in enumerate(z) if v) for z in D if sum(z)==3}=={
        tuple(sorted((i+j)%7 for j in (0,1,3))) for i in range(7)}
    assert all(D[z]==1 for z in D if sum(z)==3)
    G=cmat('0011110')
    for S in combinations(range(7),3):
        assert Counter(tuple(z[j] for j in S) for z in D)==dict.fromkeys(product(range(2),repeat=3),2)
        J=[i for i in range(7) if i not in S]
        assert any(abs(det3([[G[i][j] for j in S] for i in R])) in (1,2)
                   for R in combinations(J,3))
    for i in range(7):
        h=[(0,0,1,0,0,-1,1)[j-i] for j in range(7)]
        for t in (0,1,3):
            j=(i+t)%7
            assert not h[j] and sum(h[k]*G[k][j] for k in range(7))==0
        assert abs(h[0]-h[1]+h[2]) in (1,2)
    print('Binary and odd layers, all 35 triples and 7 shifts passed')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Please enable assertions')
    binary=[list(map(int,r)) for r in ['010011','100101','000111','011010','101100','111000']]
    rows=['0110011','0022220']
    for G,p,counts in [(binary,2,[19,45]),(cmat('001110'),3,[49,120,560])]+[
        (cmat(r),3,[57,210,1920]) for r in rows]:
        assert signatures(G,p)==counts
        print('Field',p,'first row',''.join(map(str,G[0])),'cuts',cuts(G,p),'phase counts',counts)
    assert cuts(cmat('0012111210'),3)==252
    print('Ten qutrits, 252 cuts passed')
    assert 19*49-211==6*5*3*8==720
    print('Six parties of size six, linearized, local and transverse',19*49,211,720)
    labeling(rows)
    for q,expected in [(4,(4,41)),(5,(5,8))]:
        assert check(q)==expected
        print('Seven parties, size',q,'subgroup and incidences',expected)
    binary_odd()
