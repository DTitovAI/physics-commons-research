"""Independent finite-state tests. All transition probabilities are rational.
States -1,0,1,... mean sleeping, empty, and active counts.
The sink index is n. Rows are nonnegative integer jump weights.
"""
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
assert __debug__

def solve(a,n):
    # Back substitution after fraction-free elimination of an absorbing chain.
    cols = len(a[0])
    size = len(a)
    last = 1
    for i in range(size):
        p = a[i][i]
        assert p > 0
        for j in range(i+1,size):
            b = a[j]
            if not b[i] and p == last:
                continue
            for k in range(i+1,cols):
                val = p*b[k] - b[i]*a[i][k]
                b[k],rem = divmod(val,last)
                assert rem == 0
            b[i]=0
        last = p
    x = [None]*size
    for i in reversed(range(size)):
        nz = [j for j in range(i+1,size) if a[i][j]]
        x[i] = tuple((F(a[i][size+k])-sum(a[i][j]*x[j][k] for j in nz))/a[i][i]
                     for k in range(n))
    return x

def jump(z,i,j):
    v=list(z)
    v[i]-=1
    if j < len(z):
        v[j]=abs(v[j])+1
    return tuple(v)

@lru_cache(None)
def tails(rows,rate,mark=None,order=None):
    # mark=(source, instruction index starting at 1, forced target, post-mark row).
    n=len(rows)
    start=((1,)*n,0 if mark is None else mark[1])
    eq={}
    todo=[start]
    while todo:
        s=todo.pop()
        if s in eq:
            continue
        z,h=s
        choices=[i for i,z_i in enumerate(z) if z_i>0]
        if not choices:
            continue
        transitions=[]
        for i in (choices if order is None else [next(j for j in order if j in choices)]):
            marked=bool(mark and i==mark[0])
            g=h-int(marked and h>0)
            freq=(z[i] if order is None else 1)
            # For an unmarked run use particle clocks, including ignored sleep attempts.
            if marked and h==1:
                transitions.append(((jump(z,i,mark[2]),g),F(freq)))
                continue
            row=mark[3] if marked and h==0 else rows[i]
            zz=list(z)
            if z[i]==1:
                zz[i]=-1
            transitions.append(((tuple(zz),g),freq*rate/(rate+1)))
            transitions.extend(((jump(z,i,j),g),freq*F(w,sum(row))/(rate+1))
                               for j,w in enumerate(row) if w)
        eq[s]=transitions
        todo.extend(a for a,b in transitions if a not in eq)
    ix={s:i for i,s in enumerate(eq)}
    mat=[]
    from math import lcm
    for s,ts in eq.items():
        scale=lcm(*(b.denominator for a,b in ts))
        r=[0]*(len(eq)+n)
        for a,b in ts:
            w=int(scale*b)
            r[ix[s]]+=w
            if a in eq:
                r[ix[a]]-=w
            else:
                assert max(a[0])<=0
                for k in range(a[0].count(-1)):
                    r[len(eq)+k]+=w
        mat.append(r)
    ans=solve(mat,n)[ix[start]]
    assert list(ans)==sorted(ans,reverse=True) and 1>=ans[0] and ans[-1]>=0
    return ans

def accessible(rows):
    n=len(rows)
    known={n}
    for _ in rows:
        known.update(i for i,row in enumerate(rows) if any(row[j] for j in known))
    return len(known)==n+1

def redirect(rows,u,v):
    b=list(rows[u])
    b[-1]+=b[v]
    b[v]=0
    return rows[:u]+(tuple(b),)+rows[u+1:]

def hits(rows,v,u):
    seen={v}
    for _ in rows:
        seen.update(j for i in tuple(seen) for j,w in enumerate(rows[i][:-1]) if w)
    return u in seen

def exhaustive():
    n=3
    choices=[[row for row in product(range(2),repeat=n+1)
              if not row[i] and sum(row)] for i in range(n)]
    graphs=cases=strict=0
    for rows in product(*choices):
        if not accessible(rows):
            continue
        graphs+=1
        a=tails(rows,F(1))
        for i,row in enumerate(rows):
            for j,w in enumerate(row[:-1]):
                if not w:
                    continue
                b=tails(redirect(rows,i,j),F(1))
                assert all(x>=y for x,y in zip(a,b))
                cases+=1
                assert (a!=b)==(a[-1]>b[-1])==hits(rows,j,i)
                strict+=int(a!=b)
    print('Three nonsinks, no loops, uniform on outgoing arcs, lambda=1.')
    print('Accessible digraphs:',graphs,'redirections:',cases,'on cycles, exactly the strict top tails:',strict)

def targeted():
    # A directed cycle, loops at both endpoints, parallel weights and a direct exit.
    rows=((1,3,0,0),(1,2,3,0),(2,0,1,1))
    n=len(rows)
    count=0
    for rate in [F(1,4),F(3)]:
        for u,v in [(0,0),(0,1),(2,0)]:
            post=redirect(rows,u,v)
            before,after=tails(rows,rate),tails(post,rate)
            assert all(x>=y for x,y in zip(before,after))
            assert (before!=after)==(before[-1]>after[-1])==hits(rows,v,u)
            for h in range(1,5):
                a=[]
                for w in range(n+1):
                    mark=(u,h,w,post[u])
                    t=tails(rows,rate,mark,tuple(range(n)))
                    assert t==tails(rows,rate,mark,tuple(reversed(range(n))))
                    a.append(t)
                for x,row in enumerate(post):
                    for k in range(n):
                        assert sum(row)*a[x][k]>=sum(r*b[k] for r,b in zip(row,a))
                        assert a[x][k]>=a[n][k]
                        count+=1
    print('Weighted loop tests, two orders, individual superharmonic inequalities:',count)

if __name__=='__main__':
    exhaustive()
    targeted()
    print('Exact finite-state checks passed. General graph result requires the proof.')
