"""Exact small analogues of the constructions in proof.md. Python 3 and SymPy."""
from itertools import product
from functools import lru_cache
from math import prod
import sympy as S

x,y,t,w,z,lam = S.symbols("x y t w z lam")

def matrices(G, variables, d, inv):
    """Formula (3). Memoized reduction realizes the finite substitution power."""
    B = list(product(range(d),repeat=len(variables)))
    pos = {k:i for i,k in enumerate(B)}
    cols = []
    for a in variables:
        p = S.Poly(-inv*G.diff(a), *variables)
        assert p.total_degree() < d
        cols.append(p.terms())
    def plus(a,b): return tuple(i+j for i,j in zip(a,b))
    @lru_cache(None)
    def reduce(a,reverse=False):
        idx=[i for i,k in enumerate(a) if k>=d]
        if not idx: return {pos[a]:S.Integer(1)}
        i=idx[-1 if reverse else 0]
        b=tuple(k-d*(j==i) for j,k in enumerate(a))
        out={}
        for e,c in cols[i]:
            for j,g in reduce(plus(b,e),reverse).items():
                out[j]=out.get(j,0)+g*c
        return {j:S.expand(q) for j,q in out.items() if S.expand(q)!=0}
    M=[]
    for i in range(len(variables)):
        m=S.zeros(len(B))
        for j,a in enumerate(B):
            a=tuple(k+(l==i) for l,k in enumerate(a))
            for row,c in reduce(a).items(): m[row,j]=c
        M.append(m)
    for a in product((0,d,d+1),repeat=len(variables)):
        assert reduce(a)==reduce(a,True)
    for i,m in enumerate(M):
        for k in M[:i]: assert (m*k-k*m).applyfunc(S.expand).is_zero_matrix
    I=S.eye(len(B))
    def apply(f):
        poly=S.Poly(f,*variables)
        return sum((c*prod((m**k for m,k in zip(M,e)),start=I)
                    for e,c in poly.terms()),S.zeros(len(B))).applyfunc(S.expand)
    for i,a in enumerate(variables):
        assert (M[i]**d+inv*apply(G.diff(a))).applyfunc(S.expand).is_zero_matrix
    return B,apply

def variations(a):
    a=[q for q in a if q]
    return sum(i!=j for i,j in zip(a,a[1:]))

def laurent_sign(a):
    terms=S.expand(a).as_ordered_terms()
    if a==0: return 0
    e=min(int(q.as_powers_dict().get(z,0)) for q in terms)
    c=S.expand(a).coeff(z,e)
    assert c.is_number and c!=0
    return int(S.sign(c))

def toy(G):
    # One variable and a degree-four objective. Multiplicities are allowed.
    B,apply=matrices(G,(x,),5,z**-2)
    s=[]
    for k in (1,2):
        H=S.Matrix(5,5,lambda i,j:S.expand(S.trace(apply(x**(i+j)*(z-G)**k))))
        assert H==H.T
        if S.expand(G.subs(x,-x)-G)==0:
            assert all(H[i,j]==0 for i in range(5) for j in range(5) if (i+j)%2)
        coef=H.charpoly(lam).all_coeffs()
        signs=list(map(laurent_sign,coef))
        assert signs[0]==1
        s.append(variations(signs)-variations([v*(-1)**i for i,v in enumerate(signs)]))
    return tuple(s)

for p in [-2,-1,0,1,2]:
    s=toy((x*x-p)**2)
    assert sum(s)==(0 if p<0 else 2 if p==0 else 4)
    print('square map, p',p,'signatures',s,'twice distinct positive-weight count',sum(s))
# An attained positive minimum, an isolated zero and a double well.
assert sum(toy((x*x-1)**2+1))==0
assert sum(toy((x-1)**4))==2
assert sum(toy((x*x-1)**2))==4
print('positive minimum, flat zero and double well passed')

# The local separation model R=x, Z=x^4, x>=0. The absent sign cell
# would require x>0 and x^4=0. Here the slack is y, w=1/v_0.
G=x**4+(x-t-y**2)**2
B,apply=matrices(G,(x,y),5,w)
M=apply(G)
blocks=[[i for i,b in enumerate(B) if b[1]%2==j] for j in [0,1]]
assert all(M[i,j]==0 and M[j,i]==0 for i in blocks[0] for j in blocks[1])
def charpoly(A):
    return S.Poly(A.charpoly(lam).as_expr(),w,t,lam,domain=S.ZZ)
C=prod([charpoly(M.extract(b,b)) for b in blocks])
assert C.degree(lam)==25
H=2+sum(abs(int(k)) for k in C.coeffs())
D=max(2,C.degree(t))
lead=S.Poly(C.as_expr().coeff(w,C.degree(w)),lam)
low=lead.nth(min(e[0] for e in lead.monoms()))
assert low!=0
for v in [S.Rational(1,9),S.Rational(2,5),1]:
    tau=v/(4*H*2) if v!=1 else S.Rational(1,8*H)
    assert G.subs({x:v,t:tau,y:S.sqrt(v-tau)})==v**4
    assert abs(low.subs(t,tau)) >= tau**D/2
    assert v**4>=tau**D/(2*H)
print('separation model: degrees w,t,lambda',C.degree_list(),'H',H,'D',D)
print('lowest nonzero lambda coefficient in leading inverse power',S.factor(low))
# Setting the slack to zero leaves exactly the residual the proof avoids.
assert G.subs({x:1,t:S.Rational(1,8),y:0})>1

# A full-rank initial seven-letter simplex for alpha. Along a path
# preserving the A marginal the other two source supports approach the edge.
def columns(b,c):
    mat=S.zeros(8,7)
    for i,mask in enumerate([0,1,2,4,8,5,10]):
        for j,k in product(range(2),repeat=2):
            a=j*k
            out_b=(mask>>k)&1
            out_c=(mask>>(2+j))&1
            mat[4*a+2*out_b+out_c,i]+=[1-b,b][j]*[1-c,c][k]
    return mat
q=S.ones(7,1)/7
A=columns(S.S.Half,S.S.Half)
print('conditional chart rank',A.rank())
assert A.rank()==7
p=A*q
for i in range(50,101):
    b=S.Rational(i,100)
    c=1/(4*b)
    M=columns(b,c)
    if M.rank()<7: break
    sol=M.gauss_jordan_solve(p)[0]
    assert M*sol==p and sum(sol)==1
    if min(sol)<=0: break
print('first sampled weight or rank obstruction at b',b,'rank',M.rank())
assert columns(1,S.Rational(1,4)).rank()<=6
print('table count',2**108,'first order',13**18,'largest parity block',7**18)
r=(9+S.sqrt(17))/16
assert S.simplify(8*r*r-9*r+2)==0
a=S.Rational(2,7)
new=S.Matrix([a,0,S.Rational(1,7),0,S.Rational(1,7),a,S.Rational(1,7)])
assert sum(new)==1 and min(new)==0 and sum(bool(q) for q in new)==5
assert (columns(r,1/(4*r))*new-p).applyfunc(S.simplify).is_zero_matrix
print('exact 7 to 5 certificate with b=(9+sqrt(17))/16, eight entries',list(p))
