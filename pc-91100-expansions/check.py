"""Independent integer-grid diagnostics for the overlap identity. Python >=3.8."""
from itertools import combinations_with_replacement
from random import Random
from collections import Counter
rng = Random(91100)

def dot(v):
    return sum(x*x for x in v)

def occup(x, y, offset, length):
    r = offset % length
    return bin(x & ((y >> r) | (y << (length-r)))).count("1")

def test(p, reflect=False):
    R = (p+1)//4
    square = {j*j % p for j in range(1,p)}
    c = [int(((-i if reflect else i) % p) in square) for i in range(p)]
    s = [c[j]-c[j-1] for j in range(p)]
    J = [i for i in range(p) if s[i]]
    assert len(J) == 2*R
    assert all(sum(c[i]*c[i-m] for i in range(p)) == R-1+R*(m==0) for m in range(p))
    wide = [i for i in J if (s[i]==1 and c[i-2]==0) or
            (s[i]==-1 and c[(i+1)%p]==0)]
    D = 4 if p<=11 else 12
    B = 2*D
    L = B*p
    X = sum(((1<<B)-1) << (B*i) for i in range(p) if c[i])
    trials = [[i]*D for i in J] + [rng.choices(J,k=D) for _ in range(10)]
    if wide:
        trials += [rng.choices(wide,k=D) for _ in range(8)]
    if p<=11:
        trials.extend(combinations_with_replacement(J,D))
    checked = negchecks = 0
    for mv in trials:
        cnt = Counter(mv)
        G = sum(1 << ((j*B+(-k-1 if s[j]>0 else k)) % L)
                for j in cnt for k in range(cnt[j]))
        assert G & X == 0 and occup(X|G,X|G,0,L)==L//2
        base = [sum(cnt[j]*(c[(j+m)%p]+c[(j+m-1)%p]+c[j-m]+c[j-m-1])
                    for j in cnt) for m in range(p)]
        for u in range(D+1):
            v = {j:s[j]*max(cnt[j]-u,0) for j in cnt}
            A2 = [sum(v[j]*(s[(j+m)%p]+s[j-m]) for j in v) for m in range(p)]
            vnorm = dot(v.values())
            if R>=25 and vnorm:
                assert dot(A2)>=R*vnorm
                assert 324*dot(min(x,0) for x in A2)>=R*vnorm
                negchecks += 1
            for m in range(p):
                left = 0
                for t in (m*B+u,m*B-u):
                    left += occup(X|G,X|G,t,L)-occup(X,X,t,L)-occup(G,G,t,L)
                assert left==base[m]-A2[m]
                checked += 1
    return len(trials),checked,negchecks

totals=[0,0,0]
for p in (7,11,19,31,43,103,151):
    for reflect in (False,True):
        totals=[x+y for x,y in zip(totals,test(p,reflect))]
print("expansions, exact offset identities, negative-part tests:",*totals)

# Test the window count independently, including the sign of the central jump.
patterns=0
for p in range(7,801,4):
    if any(p%q==0 for q in range(2,int(p**0.5)+1)):
        continue
    for sign in (1,-1):
        residues={(sign*i*i)%p for i in range(1,p)}
        cc=[int(i in residues) for i in range(p)]
        z=[]
        good=set()
        for j in range(p):
            A,B,C,D=[cc[(j+i)%p] for i in (-2,-1,0,1)]
            z.append((-1)**(A+B+C+D))
            if A==B and C==D and A!=C:
                good.add(j)
        assert 8*len(good)==p+2+sum(z)
        assert sum(1 for i in range(p) if z[i]!=z[i-1])==(p+1)//2
        assert 16*len(good)>=p+5
        use={j for j in good if j not in (p-1,0,1,2,(p+1)//2)}
        assert {(1-j)%p for j in use}==use
        for j in use:
            assert cc[j]-cc[j-1]==cc[(1-j)%p]-cc[-j]
        patterns+=1
print("four-bit window tests:",patterns)

print("PASS (finite diagnostics only)")
