"""Small analytic controls for the written proof. Python standard library."""
from itertools import product
from math import comb, exp, log, pi, sin, sqrt
from fractions import Fraction as Q
from random import Random

def close(a,b):
    assert abs(a-b)<2e-9*(1+abs(a)+abs(b)),(a,b)

# Small physical density matrices, with trace one (ordinary trace).
# Marginals also have trace one. Express the normalized-trace proof in
# this convention independently, retaining every power of two.
L=5
N=1<<L
rng=Random(2715)

def bit(i,p):
    return (i>>p)&1

def product_density(delta):
    vals=[]
    for i in range(N):
        v=1-bit(i,0)
        for p in range(1,L):
            v*=(1+delta*(1-2*bit(i,p)))/2
        vals.append(v)
    return [[v if i==j else 0 for j in range(N)] for i,v in enumerate(vals)]

def cnot(R,a,b):
    q=[i^(bit(i,a)<<b) for i in range(N)]
    return [[R[u][v] for v in q] for u in q]

def orbit(R):
    # Unitary two-site rotations in the 00,11 plane and the 01,10 plane.
    for step in range(17):
        a,b=rng.sample(range(L),2)
        c,s=3/5,rng.choice([1,-1,1j,-1j])*4/5
        R=[row[:] for row in R]
        mask=(1<<a) ^ ((1<<b) if step%3 else 0)
        pairs=[(i,i^mask) for i in range(N) if not bit(i,a)]
        for i,j in pairs:
            for k in range(N):
                x,y=R[i][k],R[j][k]
                R[i][k],R[j][k]=c*x+s*y,-s.conjugate()*x+c*y
        for i,j in pairs:
            for k in range(N):
                x,y=R[k][i],R[k][j]
                R[k][i],R[k][j]=c*x+s.conjugate()*y,-s*x+c*y
    return R

def reduced(R,I):
    a,b=I
    w=max(0,b-a)
    n=1<<w
    mask=(n-1)<<a
    return [[sum(R[t|(i<<a)][t|(j<<a)] for t in range(N) if not t&mask)
             for j in range(n)] for i in range(n)]

def purity(R,I):
    A=reduced(R,I)
    return len(A)*sum(abs(z)**2 for row in A for z in row)

R=product_density(1/4)
# SWAP changes local purity, ruling out the unchanged-marginal shortcut.
Rsw=cnot(cnot(cnot(R,0,4),4,0),0,4)
close(purity(R,(4,5)),17/16)
close(purity(Rsw,(4,5)),2)
close(purity(R,(0,5)),purity(Rsw,(0,5)))
print("swap control: bath-site normalized purity 17/16 -> 2, total unchanged")

def study(R,a,b,s):
    # Interior X and exterior weighted Z. A shell meeting the right cut.
    m=1<<(b-a)
    A=reduced(R,(a,b))
    F=purity(R,(a,b))
    G=purity(R,(a,min(L,b+2*s)))
    H=purity(R,(a,max(a,b-2*s)))
    d=0j
    deriv=0j
    max_ratio=0.
    def loc(t):
        return (t>>a)&(m-1)
    def same(i):
        return (i&~((m-1)<<a))
    for p in range(a,b):
        pairs=[(j,(-1)**j*(j-p)**(-2.25)) for j in range(b,L) if s<=j-p<2*s]
        if not pairs:
            continue
        v=sum(c*c for j,c in pairs)
        y=[sum(c*(1-2*bit(t,j)) for j,c in pairs) for t in range(N)]
        u=1<<p
        # Direct trace of rho D_I Y X and the two positive factors in (4).
        t1=t2=z=0j
        for i in range(N):
            for j in range(N):
                if same(i)!=same(j):
                    continue
                aji=m*A[loc(j)][loc(i)]
                z+=R[i][j]*m*A[loc(j)][loc(i^u)]*y[i]
                t1+=R[i][j]*aji*y[i]**2
                t2+=R[i][j]*m*A[loc(j^u)][loc(i^u)]
        assert t2.real<=F+1e-10 and t1.real>=-1e-10
        assert abs(z)**2 <= (t1*t2).real+1e-9
        assert t1.real/F<=4*v*(1+log(2*G/F)/2)+1e-10
        max_ratio=max(max_ratio,t1.real/(v*F))
        d+=-2j*(z-z.conjugate())
        # Check the same derivative by partial trace of -i[V,rho].
        dr=[[-1j*(y[i]*R[i^u][j]-R[i][j^u]*y[j]) for j in range(N)]
            for i in range(N)]
        da=reduced(dr,(a,b))
        deriv+=2*m*sum(da[i][j]*A[j][i] for i in range(m) for j in range(m))
    close(d,deriv)
    # At fixed exterior site the distance shell gives at most s terms.
    assert abs(deriv)<=4*sqrt(2)*s**(-0.75)*sqrt(max(0,(G-F)*(F-H)))+1e-9
    return abs(deriv),max_ratio

def intervals(R):
    # Sum all formal endpoints analytically by geometric tails.
    u=1/16
    q=exp(-2*u)
    for h in (1,2,4,8):
        S=ext=shr=0.
        for a in range(L):
            for b in range(a+1,L+1):
                # If b=L, split fictitious endpoints into h+1 groups.
                for extra in (range(h+1) if b==L else [0]):
                    wt=q**(b-a+extra)/(1-q if a==0 else 1)
                    if b==L and extra==h:
                        wt/=1-q
                    S+=wt*purity(R,(a,b))
                    ext+=wt*purity(R,(a,min(L,b+h)))
                    shr+=wt*purity(R,(a,max(a,min(L,b+extra-h))))
        assert ext<=S*q**(-h)+1e-8 and shr>=S*q**h-1e-8

results=[]
for n in range(6):
    R=orbit(R)
    intervals(R)
    for a in range(L):
        for b in range(a+1,L):
            for s in [1,2,4]:
                results.append(study(R,a,b,s))
assert max(x for x,_ in results)>1e-3
print("regional tests",len(results),"max absolute derivative %.6f"%max(x for x,_ in results),
      "and 24 weighted endpoint tests")

# Direct word membership versus product of gap constraints for each
# selection of scales. A single-site label is always allowed.
letters=[(1,i) for i in (1,2,3)]+[(2,i) for i in (1,2)]+[(0,1)]
length=5
checked=0
for word in product(letters,repeat=length):
    records={1:[],2:[]}
    for p,(s,k) in enumerate(word):
        if s and (not records[s] or records[s][-1][1]<k):
            records[s].append((p,k))
    signs=0
    for subset in [(1,),(2,),(1,2)]:
        if not all(len(records[s])>=2 for s in subset):
            continue
        signs+=1 if len(subset)==1 else -1
        selected={p:(s,k) for s in subset for p,k in records[s][:2]}
        limit={s:0 for s in subset}
        for p,(s,k) in enumerate(word):
            if p in selected:
                assert k>limit[s]
                limit[s]=k
                if records[s][1][0]==p:
                    del limit[s]
            elif s in limit:
                assert k<=limit[s]
    assert signs==any(len(seq)>=2 for seq in records.values())
    checked+=1
print("two-scale record words",checked)

# Reversible majority, controlled rotations and exact sign modulation.
for a,b,c in product(range(2),repeat=3):
    v=4*a+2*b+c
    w={4:3,3:4}.get(v,v)
    assert (w>>2)==int(a+b+c>=2)
for delta in [0.5,0.4,0.25]:
    n=round(100/delta**2)
    err=0.
    prob=Q(str((1+delta)/2))
    for k in range(n+1):
        mass=float(comb(n,k)*prob**k*(1-prob)**(n-k))
        M=2*k-n
        for z in (-1,1):
            ang=pi/2-pi*z*M/(2*n*delta)
            val=sin(ang/2+(pi/2 if z<0 else 0))**2
            close(val,sin(pi*(M-n*delta)/(4*n*delta))**2)
        err+=mass*val
    assert err<=pi*pi/(16*n*delta**2)<1/12
    print("cooling",n,"error %.7f"%err)

def weight(M):
    return min(grid,key=lambda f:abs(f-Q(12,M)))
p=7
grid=[Q(2*i+1-2**p,2**p) for i in range(2**p)]
lookup={sum(Q(a,2**(j+1)) for j,a in enumerate(s)):s
        for s in product([-1,1],repeat=p)}
assert sorted(lookup)==grid
for M,N2 in product(range(12,37),repeat=2):
    v,w=map(weight,[M,N2])
    phase=sum(Q(M*N2*s*t,2**(j+k+2))
              for j,s in enumerate(lookup[v]) for k,t in enumerate(lookup[w]))
    assert phase==M*N2*v*w and abs(phase/144-1)<=Q(9,2**p)
print("625 exact two-bank sign tests")

for i in range(51,100):
    x=Q(i,100)
    for j in range(1,61):
        g=x*j/120
        beta=1-x+g
        lhs=1-beta-x*(beta-(Q(3,2)-x)*g)
        assert lhs==x*x-g*(1+x*x-x/2)>=x*(x-Q(1,2))*(2-x)/2>0
print("2940 exact exponent checks including the upper gamma endpoint")
