"""Rational arithmetic certificate. Run python3 check.py without -O. No data files."""
from fractions import Fraction as F
from itertools import product

assert __debug__
def eye(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))
def T(A): return list(map(list,zip(*A)))
def mv(A,x): return [dot(a,x) for a in A]
def mm(A,B): return [mv(T(B),a) for a in A]
def add(*args): return [sum(s) for s in zip(*args)]
def mul(a,x): return [a*b for b in x]
def norm(x): return max(map(abs,x))
def solve(A,B):
    # full column rank, possibly overdetermined, multiple right hand sides
    C=[x+y for x,y in zip(A,B)]
    n=len(A[0])
    for j in range(n):
        k=next(i for i in range(j,len(A)) if C[i][j])
        C[j],C[k]=C[k],C[j]
        C[j]=mul(1/C[j][j],C[j])
        for i in range(len(C)):
            if i!=j and C[i][j]: C[i]=add(C[i],mul(-C[i][j],C[j]))
    assert all(not any(row) for row in C[n:])
    return [row[n:] for row in C[:n]]
def parity(x): return bin(x).count('1')%2
def pauli(s,j):
    return (s>>j&1)+2*((s>>((j+1)%5)^s>>((j-1)%5))&1)
def weight(s): return sum(bool(pauli(s,j)) for j in range(5))
masks=[0,5,21,18,22,23,19,7,3]
assert sorted(masks+[s^8 for s in masks])==[s for s in range(32) if 2 not in (pauli(s,0),pauli(s,1))]
def sym(h):
    w,x,y,u,v,a,b,c,d=h
    return [w,(x+u)/2,(y+v)/2,a,(b+c)/2,d]
J0=T([sym(h) for h in eye(9)])
zeros=[F(0)]*9
J=J0+[zeros]*6
def graph(l):
    x=sym([F((-1)**parity(l&s)) for s in masks])
    return [F(0)]*6+x if l&8 else x+[F(0)]*6
sets=[[0,8],[0,28],[0,9],[0,14],[0,4],[3,31],[3,23],[0,3,24,27]]
C=T([mul(F(1,len(U)),add(*(graph(k) for k in U))) for U in sets])
def goal(r):
    b=r**3*(1+r)/2
    d=r**3*(1-r)/2
    return [(1+r**3)/2,b,b,r*b,r*b,b,(1-r**3)/2,-d,d,r*d,-r*d,-d]
def goalprime(r):
    return [(3*u*r*r+4*v*r**3+5*w*r**4) for u,v,w in coeff]
coeff=[]
for q in [1,-1]:
    for s in [0,5,21,23,7,3]:
        coeff.append([F((weight(s)==w)+q*(weight(s^8)==w),2) for w in (3,4,5)])
for r in [F(0),F(1,2),F(1)]:
    assert goal(r)==sum(([sum(r**weight(s^i)*q**(i//8)/2 for i in [0,8]) for s in [0,5,21,23,7,3]] for q in [1,-1]),[])
def cones():
    w,x,y,u,v,a,b,c,d=eye(9)
    for j,s in product(range(2),(-1,1)):
        yield [add(e,mul(s,f)) for e,f in zip((w,x,y),[(u,a,c),(v,b,d)][j])]
cones=list(cones())
def apply(L,h):
    p,x,y=L
    return add(mul(dot(p,h),p),mul(-dot(x,h),x),mul(-dot(y,h),y))
def split(t): return t[:9],t[9:17],t[17],t[18:30],t[30:]
def system(t):
    h,z,r,l,k=split(t)
    M=[apply(L,h) for L in cones]
    return (add(mv(J,h),mv(C,z),mul(-1,goal(r)))+mv(M,h)
            +add(mv(T(J),l),mv(T(M),k))+mv(T(C),l)+[l[3]-1])
def differential(t,dt):
    h,z,r,l,k=split(t)
    a,b,c,d,e=split(dt)
    M=[apply(L,h) for L in cones]
    B=[apply(L,a) for L in cones]
    return (add(mv(J,a),mv(C,b),mul(-c,goalprime(r)))+mul(2,mv(M,a))
            +add(mv(T(J),d),mv(T(M),e),mv(T(B),k))+mv(T(C),d)+[d[3]])
def jac(t): return T([differential(t,e) for e in eye(34)])
def refine(t):
    y=solve(jac(t),[[a] for a in system(t)])
    return [round(a-b[0],42) for a,b in zip(t,y)]
seed="""0.69986633527290865 0.45573357220963778 0.5189425854359927
0.69061119284631911 0.68955085438929442 0.46091511611373309
0.45629000468686154 0.52661130528394584 0.52924304798669897
0.045396640697743192 0.028951727440598651 0.07983000589072
0.090793281395486369 0.00053879851299446456 0.0018917216518513716
0.030804938128167869 0.021926551009526039 0.90090857707030425
-5.0859843889225971 1.6344005331514233 -1.1976484793061135 1
2.7608964254608033 2.888335909616484 -1.7816239730773447 0
-0.43675205384530991 0 0 0.21837602692265495
136.37749766483466 0.32002883117148545 134.74767283613946 1.4313996528208213"""
t=refine(refine(list(map(F,seed.split()))))
h,z,r,l,k=split(t)
eps=F(1,10**18)
D=jac(t)
Y=solve(D,eye(34))
assert mm(Y,D)==eye(34)
assert max(sum(map(abs,a)) for a in Y)<10**7
assert norm(mv(Y,system(t)))<eps/2
assert eps*10**7*1000<F(1,2) and 0<r-eps<r+eps<1
assert min(z+k)>eps
assert all(dot(L[0],h)>2*eps for L in cones)
assert l[6]+sum(map(abs,l[7:]))+6*eps<0
assert F('0.09909142292969')<1-r-eps<1-r+eps<F('0.09909142292971')
a3,a4,a5=[dot(l,v)-12*eps for v in T(coeff)]
assert r-eps>F(9,10) and min(a4,a5)>0 and 3*a3+4*a4*F(9,10)>0
print("Root certified, inverse norm < 10^7, box radius 10^-18")
print("Positive mixture and cone multipliers, strict ray separation")
print("0.09909142292969 < p_star < 0.09909142292971")


def split_rows(j):
    rows=set()
    for i,b in product(range(2),repeat=2):
        a,d=masks[1+i],masks[3+b]
        def anti(s,t):
            u,v=pauli(s,j),pauli(t,j)
            return int(u!=v and u*v!=0)
        ab,aq,bq=anti(a,d),anti(a,8),anti(d,8)

        groups={}
        for s,t,u in product((-1,1),(-1,1),range(2)):
            e=[F(0)]*18
            for m,v in [(0,1),(1+i,s),(3+b,t),(5+2*i+b,s*t)]:
                e[9*u+m]=F(v)
            rows.add(tuple(mul(-1,e)))
            groups.setdefault(s**bq*t**aq*(-1)**(u*ab),[]).append(e)
        if not (ab+aq+bq): continue
        for g in groups.values():
            assert len(g)==4
            for e in g:
                rows.add(tuple(add(mul(2,e),mul(-1,add(*g)))))
    return sorted(rows)
# Positive linear combination of allowed rows, modulo C^T lambda = 0.
block=[row+zeros for row in J0]+[zeros+row for row in J0]
for j,ids in [(2,[8,9,10,11,19,23,29,38,58,59,62]),
              (3,[6,7,18,19,21,25,30,33,43,51,54])]:
    rows=split_rows(j)
    A=T([rows[i] for i in ids])
    # Solve A X + H C^T = block^T for X. Find independent rows first.
    piv=[]
    for i,row in enumerate(C):
        y=row[:]
        for u,v in piv: y=add(y,mul(-y[u],v))
        if any(y):
            u=next(k for k in range(8) if y[k])
            piv.append((u,mul(1/y[u],y)))
    assert len(piv)==8
    # Orthogonal projector onto ker C^T.
    P=mm(C,solve(mm(T(C),C),T(C)))
    Q=[add(a,mul(-1,b)) for a,b in zip(eye(12),P)]
    assert mm(Q,C)==[[0]*8]*12
    R=mm(T(block),Q)
    X=solve(A,R)
    assert mm(A,X)==R
    assert all(dot(x,l)>sum(map(abs,x))*eps for x in X)
    print("Split isolating trusted site",j,":",len(rows),"rows,",len(ids),"positive multipliers")
print("Reflection covers site 4. Certificate complete.")

