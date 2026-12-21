"""Internal tests for PC-3070. Exact transport on small weighted graphs, ODE check on a cycle."""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from math import log, exp, ceil

def compositions(n,total):
    for s in combinations(range(1,total),n-1):
        yield tuple(b-a for a,b in zip((0,)+s,s+(total,)))

def geodesics(n,E):
    inf = 10**6
    D = [[(0,0,(i,)) if i==j else (inf,inf,()) for j in range(n)] for i in range(n)]
    for (i,j),w in E.items():
        D[i][j]=(w,1,(i,j))
        D[j][i]=(w,1,(j,i))
    for k,i,j in product(range(n),repeat=3):
        a,b,P=D[i][k]
        c,d,Q=D[k][j]
        D[i][j]=min(D[i][j],(a+c,b+d,P+Q[1:]))
    if any(t[0]==inf for row in D for t in row):
        return None
    return D

def check(D,p,q):
    n=len(D)
    rows=range(n)
    # Assign integer units. Integrality of transportation gives optimal lexicographic pair.
    starts=[i for i in rows for _ in range(p[i])]
    @lru_cache(None)
    def solve(residual):
        if not any(residual):
            return 0,0,()
        i=starts[len(starts)-sum(residual)]
        def candidates():
            for j in rows:
                if not residual[j]:
                    continue
                other=list(residual)
                other[j]-=1
                c,h,U=solve(tuple(other))
                yield c+D[i][j][0]**2,h+D[i][j][1],(j,)+U
        return min(candidates())
    cost,hops,ends=solve(q)
    pairs=list(zip(starts,ends))
    # alpha_i - alpha_x <= c_iy - c_xy for every assigned x,y.
    alpha=[0]*n
    for _ in rows:
        for x,y in pairs:
            for i in rows:
                alpha[i]=min(alpha[i],alpha[x]+D[i][y][0]**2-D[x][y][0]**2)
    beta=[min(D[i][j][0]**2-alpha[i] for i in rows) for j in rows]
    assert all(alpha[x]+beta[y]==D[x][y][0]**2 for x,y in pairs)
    for sign in [1,-1]:
        mass=[{0:m} for m in p]
        ns=0
        for x,y in sorted(pairs,key=lambda xy:(alpha[xy[0]],sign*xy[0],sign*xy[1])):
            P=D[x][y][2]
            for a,b in zip(P,P[1:]):
                assert list(mass[a])==[D[x][a][0]]
                d,=mass[a]
                mass[a][d]-=1
                if not mass[a][d]:
                    del mass[a][d]
                f=d+D[a][b][0]
                mass[b][f]=mass[b].get(f,0)+1
                ns+=1
        assert ns==hops and tuple(sum(v.values()) for v in mass)==q
        assert sum(m*d*d for v in mass for d,m in v.items())==cost
    return cost,hops

def enumeration():
    count=graphs=0
    for n in (3,4):
        edges=list(combinations(range(n),2))
        laws=list(compositions(n,6))
        seen=set()
        for mask in range(1<<len(edges)):
            for case in range(4):
                E={e:1+(a*case+case//2)%3 for a,e in enumerate(edges) if mask>>a&1}
                if tuple(E.items()) in seen:
                    continue
                seen.add(tuple(E.items()))
                D=geodesics(n,E)
                if D is None:
                    continue
                graphs+=1
                for p,q in product(laws,repeat=2):
                    check(D,p,q)
                    count+=1
    print('exact tests, graphs / endpoint pairs / orders:',graphs,count,2*count)
    for weight,expected in [(2,(6,3)),(3,(6,4))]:
        D=geodesics(3,{(0,1):1,(1,2):1,(0,2):weight})
        assert check(D,(3,1,1),(1,1,3))==expected
    wrong=(4*F(4,3)+F(2,3)*2)/5
    assert wrong==F(4,3)>F(6,5)
    print('wrong schedule:',wrong,'optimal:',F(6,5))

# The time unit can be rescaled on each pulse. Evaluate a triangle with
# edge lengths 1,1,2 so the direct leg matters to the secondary objective.
arcs=[(0,1),(1,0),(1,2),(2,1),(0,2),(2,0)]
ell=[1,1,1,1,2,2]
p=[.6,.2,.2]
q=[.2,.2,.6]

def rhs(V,k):
    # State P, unnormalized first and second length moments, last arc masses,
    # activity, entropy, immediate reversals.
    out=[0.]*18
    rates=[0.]*3
    for a,(i,j) in enumerate(arcs):
        rates[i]+=k[a]
        flux=V[i]*k[a]
        out[15]+=flux
        out[16]+=flux*log(flux/(V[j]*k[a^1]))
        out[17]+=V[9+(a^1)]*k[a]
        out[9+a]+=flux
        l=ell[a]
        out[i]-=flux
        out[j]+=flux
        out[i+3]-=k[a]*V[i+3]
        out[j+3]+=k[a]*(V[i+3]+l*V[i])
        out[i+6]-=k[a]*V[i+6]
        out[j+6]+=k[a]*(V[i+6]+2*l*V[i+3]+l*l*V[i])
    for a,(i,j) in enumerate(arcs):
        out[9+a]-=rates[j]*V[9+a]
    return out

def solve(V,K,t0,t1,density):
    n=max(4,ceil((t1-t0)*density))
    h=(t1-t0)/n
    for it in range(n):
        t=t0+it*h
        def step(d,c):
            return [x+c*h*y for x,y in zip(V,d)]
        a=rhs(V,K(t))
        mid=K(t+h/2)
        b=rhs(step(a,.5),mid)
        c=rhs(step(b,.5),mid)
        d=rhs(step(c,1.),K(t+h))
        V=[u+h*(i+2*j+2*k+l)/6 for u,i,j,k,l in zip(V,a,b,c,d)]
    return V

def triangle(e,density):
    # A clock change makes the two prescribed masses logistic.
    V=p+[0.]*15
    z=p[:]
    se=[0.]*3
    me=[0.]*3
    for r in [1-e,e]:
        for i,j in [(1,2),(0,2),(0,1)]:
            m=r/5
            total=z[i]+z[j]
            a=log(z[j]/z[i])
            b=log((z[j]+m)/(z[i]-m))
            H=[.5]*3
            H[i],H[j]=1.,0.
            # Flux per unit prescribed current
            f=[(1-.5*e**3 if {x,y}=={i,j} else e**3)*(H[x]+e/(1-e))
               for x,y in arcs]
            for t in range(3):
                l,r0=f[2*t:2*t+2]
                h=log(l/r0)
                se[t]+=m*(l-r0)*h
                me[t]+=m*(l-r0)/h
            def K(t):
                y=1/(1+exp(-t))
                u=z[:]
                u[i],u[j]=total*(1-y),total*y
                k=[total*y*(1-y)*f[o]/u[x] for o,(x,y1) in enumerate(arcs)]
                assert min(k)>0 and abs((k[0]*k[2]*k[5])/(k[1]*k[3]*k[4])-1)<1.e-10
                return k
            V=solve(V,K,a,b,density)
            z[i]-=m
            z[j]+=m
            assert max(abs(x-y) for x,y in zip(V[:3],z))<2.e-10
    assert max(abs(x-y) for x,y in zip(V[:3],q))<2.e-10
    gap=sum(V[6:9])-1.2
    A,S,R=V[15:]
    from math import tanh,sqrt
    B=sum(l*sqrt(s*u)/tanh(.5*sqrt(s/u)) for l,s,u in zip([1,1,2],se,me))
    gap2=gap+B**2-sum(V[3:6])**2
    assert abs(sum(se)-S)<2.e-8 and abs(S-.6*log(1/e))<3*e**3*log(1/e)+2.e-8
    assert gap>=2*R>=0 and gap-1.e-9<=gap2<60*e
    assert S>=A*log(A/(2*gap*(1+A)))-0.5
    return gap,gap2,S,S/log(1/e),R

if __name__=='__main__':
    enumeration()
    D=geodesics(7,{(i,(i+1)%7):1 for i in range(7)})
    assert check(D,(3,1,1,1,1,1,1),(1,1,1,3,1,1,1))==(7,7)
    print('unit seven-cycle, W1=6/9, quadratic cost=7/9, H=7/9')
    print('eps | kinetic gap | thermodynamic gap | entropy | entropy/log(1/eps) | mean reversals')
    for eps in [.01,.001,.0001,.00001,.000001]:
        v=triangle(eps,64)
        w=triangle(eps,128)
        assert max(abs(x-y) for x,y in zip(v,w))<2.e-8
        print(eps,*[format(x,'.10g') for x in w])
