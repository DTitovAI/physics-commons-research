"""Integer/rational certificate. Python >=3.9, no external packages."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import isqrt, factorial, comb

visible = (9,12,28,31,32,67,70,71)
labels = (9,12,28,32,67,70,71)
D, W, H, B, N = 6,72,5000,10**410,15
err = F(1,10**245)
r = F(1,10**9)

def grid():
    assert all(a+b not in labels for a,b in combinations(labels,2))
    mask = [(1<<labels.index(i)) if i in labels else 0 for i in range(W+1)]
    full = (1<<len(labels))-1
    ans = []
    for t in (71,72):
        for a,b,c,d in combinations_with_replacement(range(t+1),4):
            z=(mask[t]|mask[a]|mask[b]|mask[c]|mask[d]|mask[t-a]|mask[t-b]|
               mask[t-c]|mask[t-d]|mask[b-a]|mask[c-a]|mask[d-a]|mask[c-b]|
               mask[d-b]|mask[d-c])
            if z==full:
                ans.append((0,a,b,c,d,t))
    assert len(ans)==2
    e=ans[0]
    assert ans[1]==tuple(e[-1]-u for u in e[::-1])
    print('Multisets tested:',sum(comb(t+4,4) for t in (71,72)))
    print('Only feasible rounded spectra:',ans)
    print('All differences:',sorted(b-a for a,b in combinations(e,2)))
    return e

def lower(e):
    # For insufficiency any set of competitors is enough. No claim to
    # enumerate all possible completions of a six-label subset.
    diffs=sorted(b-a for a,b in combinations(e,2))
    assert len(set(diffs))==15
    bit=[1<<diffs.index(i) if i in diffs else 0 for i in range(W+1)]
    rivals={}
    for t in (70,71,72):
        for a,b,c,d in combinations_with_replacement(range(t+1),4):
            if a>t-d:continue
            z=(bit[t]|bit[a]|bit[b]|bit[c]|bit[d]|bit[t-a]|bit[t-b]|bit[t-c]|
               bit[t-d]|bit[b-a]|bit[c-a]|bit[d-a]|bit[c-b]|bit[d-b]|bit[d-c])
            if z!=32767 and bin(z).count('1')>=6:
                rivals[z]=(0,a,b,c,d,t)
    total=0
    for six in combinations(diffs,6):
        mask=sum(bit[i] for i in six)
        alt=next(v for z,v in rivals.items() if z&mask==mask)
        g=sorted(b-a for a,b in combinations(alt,2))
        assert g!=diffs and set(six).issubset(g) and 0<=alt[0]<=alt[-1]<=72
        total+=1
    assert total==5005
    print('Six-label sets with explicit competitors:',total)

def cosB(i):
    # cosine at i/H times B to within 320 integer units
    assert 0<=i<=H and factorial(320)>B
    term=total=B
    for k in range(1,160):
        term=-(term*i*i//(H*H*(2*k)*(2*k-1)))
        total+=term
    return total

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def fixture(old):
    E=(0,1,4,13,32,71)
    if old:
        p=(2,1,1,1,1,1)
        u,v=(0,1,1,-3,1,0),(1,1,1,0,-2,-2)
        assert dot(u,v)==dot(p,u)==dot(p,v)==0
        def q(i,j):
            return sum(F(x[i]*x[j],dot(x,x)) for x in (u,v))
    else:
        # 25 times an orthogonal matrix
        O=((0,15,20),(15,-16,12),(20,12,-9))
        assert all(dot(O[i],O[j])==625*(i==j) for i in range(3) for j in range(3))
        p=tuple(-sum(row) for row in O)+(25,25,25)
        assert all(p)
        def q(i,j):
            if i>j: return q(j,i)
            return F(O[i][j-3],50) if i<3<=j else F(int(i==j),2)
    for i in range(6):
        assert sum(q(i,j)*p[j] for j in range(6))==0
        for k in range(6):
            assert sum(q(i,j)*q(j,k) for j in range(6))==q(i,k)
    w={E[j]-E[i]:2*q(i,j)*p[i]*p[j]/dot(p,p) for i,j in combinations(range(6),2) if q(i,j)}
    assert sum(abs(x) for x in w.values())<=3
    print('Fixture only. Visible lines:',sorted(w),'negative:',sum(x<0 for x in w.values()))
    if not old: assert sorted(w)==list(visible)
    raw=[]
    for i in range(1,58 if old else 48):
        v=sum(w[g]*(cosB(g*i)-B) for g in w)
        s=v.numerator//v.denominator
        assert 0<=4*s<B
        raw.append(s*(B-s))  # units of 1/(3 B^2)
    return raw

def solve(mat):
    # Solve an augmented integer system by exact, fraction-free elimination
    a=[row[:] for row in mat]
    d=len(a)
    prev=1
    for i in range(d):
        j=next(j for j in range(i,d) if a[j][i])
        a[i],a[j]=a[j],a[i]
        piv=a[i][i]
        for j in range(i+1,d):
            for k in range(i+1,d+1):
                num=a[j][k]*piv-a[i][k]*a[j][i]
                assert num%prev==0
                a[j][k]=num//prev
            a[j][i]=0
        prev=piv
    x=[0]*d
    for j in reversed(range(d)):
        x[j]=F(a[j][-1]-dot(a[j][:d],x),a[j][j])
    return x

def certify(raw,d):
    # No level table, list of other lines, matrix entries or weights as inputs
    assert W*(len(raw))<H and len(raw)==2*(N+d)+1
    s=[]
    for c in raw:
        k=isqrt(B*B-4*c)
        assert k*k==B*B-4*c and 4*c*4<3*B*B and (B-k)%2==0
        assert F(c,3*B*B)+err<F(1,16)
        s.append((B-k)//2)
    t=len(s)//2
    sym=[s[t+j]+s[t-j] for j in range(t+1)]
    # Monomial moments, all scaled by 2 B 2^t
    u=[sum(comb(j,k)*sym[abs(j-2*k)] for k in range(j+1))<<(t-j) for j in range(t+1)]
    M=[a-b for a,b in zip(u,u[1:])] # insert 1-x
    scale=2*B*(1<<t)
    margins=[]
    for g in labels:
        z=cosB(g)
        y=F(z,B)
        assert 320*10**10<B and r+F(320,B)<F(8,200*H*H)
        p=solve([M[j:j+d]+[scale*z**j*B**(d-1-j)] for j in range(d)])
        a=dot(p,M)/scale
        b=max(abs(dot(p,M[j:j+d])/scale-a*y**j) for j in range(N+1))
        defect=(2**N)*(b+12*err*sum(map(abs,p)))
        assert abs(a)*r**N>defect
        margins.append(abs(a)*r**N//defect)
    print(len(raw),'raw samples. Seven certified. Minimum integer safety factor:',min(margins))
    assert min(margins)>1

if __name__=='__main__':
    for old in (False,True):
        certify(fixture(old),13 if old else 8)
    lower(grid())
