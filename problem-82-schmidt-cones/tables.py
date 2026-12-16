"""Build local response mixtures and check all cells against complex amplitudes."""
from fractions import Fraction as F
from itertools import product
if not __debug__:raise ValueError("assertions required")
zero=F(0)
one=F(1)
P,N,E=(one,zero,zero),(zero,one,zero),(zero,zero,one)
def mix(p,a,b):
    assert 0<=p<=1
    return tuple(p*x+(1-p)*y for x,y in zip(a,b))
def norm(z):return z[0]**2+z[1]**2
def amp(x,y,q,a,b):
    # Bra components of the two orthogonal eigenvectors.
    def bra(z,k):
        r,t=z
        return ((r,-t),(one,zero)) if k==0 else ((one,zero),(-r,-t))
    def mul(z,w):
        return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]
    v,w=bra(x,a),bra(y,b)
    t,u=mul(v[0],w[0]),mul(v[1],w[1])
    return norm((t[0]+q*u[0],t[1]+q*u[1]))/((1+norm(x))*(1+norm(y)))
def test(q,z,w,second=False):
    eta=F(200,303) if second else F(2,3)
    s=1-eta
    assert 0<q<=1 and z and w
    axes=[z,w]
    size=list(map(len,axes))
    n=max(8,*size)
    if second:assert n==8 and q>F(19,200)
    d=F(3,100) if second else one/(9*n)
    assert all(norm(x)<=d*d for x in z+w)
    ranges=[range(k) for k in size]
    pairs=list(product(*ranges))
    A,B=ranges
    unit=eta**2/(1+q*q)
    clicks={(i,j,a,b):unit*amp(z[i],w[j],q,a,b) for i,j in pairs
            for a,b in product(range(2),repeat=2)}
    def marg(x):
        y=norm(x)
        return (unit*(q*q+y)/(eta*(1+y)),unit*(1+q*q*y)/(eta*(1+y)),s)
    singles=[[marg(x) for x in row] for row in axes]
    def target(i,j,a,b):
        if a==2:return s*singles[1][j][b]
        if b==2:return s*singles[0][i][a]
        return clicks[i,j,a,b]
    blocks=[]
    def add(t,f,g,k=0):
        assert t>=0
        if t:blocks.append((t,[f,g][k],[g,f][k]))
    def paid(k,i,a):
        return sum(h*row[1+k][i][a] for row in blocks for h in [row[0]])
    if not second and 16*n*q*q<=1:
        c=unit*q*q
        ell=1-F(23,50*n)
        def G(i,j,k=0):
            return clicks[(i,j,0,0) if k==0 else (j,i,0,0)]/c
        core=[[norm(x)<=4*q*q for x in row] for row in axes]
        U=[[max(G(i,j,k) for j in ranges[1-k]) for i in ranges[k]] for k in range(2)]
        for k in range(2):
            R,S=ranges[k],ranges[1-k]
            r,t=core[k],core[1-k]
            C,D=U[k],U[1-k]
            add(c*ell/2,[P for i in R],[P if t[j] else E for j in S],k)
            for i in R:
                if not r[i] or C[i]==ell:continue
                add(c*(C[i]-ell)/2,
                    [P if h==i or not r[h] else E for h in R],
                    [mix((G(i,j,k)-ell)/(C[i]-ell),P,N) if t[j] else E for j in S],k)
            fill=[(ell-sum(G(i,j,k)-ell for i in R if r[i]))/2 if t[j] else zero for j in S]
            length=max(fill)
            if length:
                add(c*length,[E if r[i] else P for i in R],[mix(x/length,P,E) for x in fill],k)
            for j in S:
                if not t[j] or D[j]==ell:continue
                add(c*(D[j]-ell),[mix((D[j]-G(i,j,k))/(2*(D[j]-ell)),N,E) if r[i]
                        else mix((G(i,j,k)-ell)/(D[j]-ell),P,N) for i in R],
                        [P if h==j else E for h in S],k)
        # Exact rational floors for the norm in the layer construction
        # are unnecessary here. Use a uniform lower bound per outer row.
        floor=[[min(G(i,j,k) for j in ranges[1-k]) if not core[k][i] else zero
                 for i in ranges[k]] for k in range(2)]
        floor=[[min(one,v) for v in line] for line in floor]
        times=sorted(set([zero,one]+sum(floor,[])))
        for t0,t1 in zip(times,times[1:]):
            for k in range(2):
                R,S=ranges[k],ranges[1-k]
                add(c*(t1-t0)/2,
                    [P if floor[k][i]>=t1 else N for i in R],
                    [P if not core[1-k][j] else N for j in S],k)
                add(c*(t1-t0)/2,
                    [P if not core[k][i] and floor[k][i]<t1 else N for i in R],
                    [P if floor[1-k][j]>=t1 else N for j in S],k)
        for i,j in pairs:
            if not core[0][i] and not core[1][j]:
                add(c*(G(i,j)-max(floor[0][i],floor[1][j])),
                    [P if h==i else N for h in A],[P if h==j else N for h in B])
        blocks=[(h,f,g) for h,f,g in blocks if any(x[0] for x in f+g)]
        for k in range(2):
            for i in ranges[k]:
                left=singles[k][i][0]-paid(k,i,0)
                if not left:continue
                probs=[]
                for j in ranges[1-k]:
                    v=[]
                    for a in range(3):
                        wanted=target(i,j,0,a) if k==0 else target(j,i,a,0)
                        spent=sum(row[0]*row[k+1][i][0]*row[2-k][j][a] for row in blocks)
                        v.append((wanted-spent)/left)
                    assert min(v)>=0 and sum(v)==1 and v[0]==0
                    probs.append(v)
                add(left,[P if h==i else N for h in ranges[k]],probs,k)
        W=sum(h for h,_,_ in blocks)
        assert W<=s*s
        # Only the (+ or +) cells need to be checked before flag completion.
        # There are five such cells. The remaining four are
        # determined by the two miss marginals and joint miss.
        cells={(i,j,a,b):zero for i,j in pairs for a,b in product(range(3),repeat=2)}
        for h,f,g in blocks:
            for i,j in pairs:
                for a,b in ((0,0),(0,1),(0,2),(1,0),(2,0)):
                    cells[i,j,a,b]+=h*f[i][a]*g[j][b]
        for i,j in pairs:
            cells[i,j,2,2]=s*s
            cells[i,j,2,1]=s-s*s-cells[i,j,2,0]
            cells[i,j,1,2]=s-s*s-cells[i,j,0,2]
            cells[i,j,1,1]=1-sum(cells[i,j,a,b] for a,b in product(range(3),repeat=2))
    else:
        for a,H in [(0,(q-d*d)**2/(1+d*d)**2),(1,(1-q*d*d)**2/(1+d*d)**2)]:
            v=(P,N)[a]
            add(unit*H,[v]*len(A),[v]*len(B))
            for i in A:
                for j in B:
                    add(clicks[i,j,a,a]-unit*H,[v if h==i else E for h in A],
                        [v if h==j else E for h in B])
        for k in range(2):
            for i in ranges[k]:
                nums=[clicks[i,j,0,1] if not k else clicks[j,i,1,0] for j in ranges[1-k]]
                h=max(nums)
                if h:add(h,[P if t==i else E for t in ranges[k]],[mix(x/h,N,E) for x in nums],k)
        W=sum(h for h,_,_ in blocks)
        S=2*d*d*(1+q)**2/(1+d*d)**2
        M0=((q-d*d)**2+(1-q*d*d)**2)/(1+d*d)**2
        assert S+M0==1+q*q
        R=4*(n*n-1)*d*d/(1+d*d)**2
        assert W<=unit*(M0+len(pairs)*S)<=eta**2*(1+R)
        assert W+2*eta*s<1
        if q==1 and all(norm(x)==0 for x in z+w) and size==[n,n]:
            assert W==eta**2*(1+R)>eta**2*(1+20*n*d*d)
        for k in range(2):
            line=[]
            for i in ranges[k]:
                x,y=[(singles[k][i][a]-paid(k,i,a))/(eta*s) for a in range(2)]
                assert min(x,y)>=0 and x+y<=1
                line.append((x,y,1-x-y))
            add(eta*s,line,[E]*size[1-k],k)
        add(1-sum(u for u,_,_ in blocks),[E]*len(A),[E]*len(B))
        assert sum(h for h,_,_ in blocks)==1
        for h,f,g in blocks:
            assert h>=0 and all(min(row)>=0 and sum(row)==1 for row in f+g)
        cells={(i,j,a,b):sum(h*f[i][a]*g[j][b] for h,f,g in blocks)
                for i,j in pairs for a,b in product(range(3),repeat=2)}
    for key,x in cells.items():
        assert x==target(*key),(key,x,target(*key))
    print("eta",eta,"q",q,"inputs",*size,"rows",len(blocks),"checked cells",len(cells))
    return len(cells)

def menu(q,n,k):
    d=one/(9*n)
    vals=[zero,d,d/2,min(d,q),min(d,2*q),min(d,3*q),min(d,72*q),d/3]
    vals.extend(d/(i+1) for i in range(n-8))
    angles=[(1,0),(-1,0),(0,1),(0,-1),(F(3,5),F(4,5)),(F(-5,13),F(12,13))]
    return [(r*angles[(i+k)%6][0],r*angles[(i+k)%6][1]) for i,r in enumerate(vals)]

total=0
for q in [one,F(1,10),F(1,12),F(1,144),F(1,300),F(1,5184),F(1,10**6)]:
    total+=test(q,menu(q,8,0),menu(q,8,1))
q=F(1,5184)
total+=test(q,[(zero,zero),(F(1,72),zero)],[(zero,zero),(-F(1,72),zero)])
total+=test(q,menu(q,11,3),menu(q,11,5)[:7])
total+=test(q,menu(q,8,0)[1:3],menu(q,8,3)[1:3])
assert total==4797
zs=[(zero,zero)]*8
total+=test(one,zs,zs)
print("Theorem 1:",total)
wide=test(one,zs,zs,True)
r=F(3,100)
boundary=[(r,zero),(-r,zero),(zero,r),(zero,-r),(F(3,5)*r,F(4,5)*r),
          (-F(5,13)*r,F(12,13)*r),(r/3,-r/2),(zero,zero)]
for q in (F(95001,10**6),F(1,10),F(1,2),one):
    wide+=test(q,boundary,boundary[1:]+boundary[:1],True)
wide+=test(F(1,8),boundary[:3],boundary[2:7],True)
assert wide==5*8*8*9+3*5*9
print("Theorem 2 larger q:",wide)
print("All exact cells:",total+wide)
