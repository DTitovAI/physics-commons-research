"""Integer checks on free Lie tests, shuffle coordinates and a four-spin chain."""
from collections import Counter
from itertools import permutations, product

def add(out,w,val):
    if val: out[w] += val
    if not out[w]: del out[w]
def concat(P,Q):
    out=Counter()
    for s,a in P.items():
        for t,b in Q.items(): add(out,s+t,a*b)
    return out
def shuffle(s,t):
    if not s or not t:
        yield s+t
    else:
        for a in shuffle(s[1:],t): yield s[0]+a
        for a in shuffle(s,t[1:]): yield t[0]+a
def times(P,Q):
    out=Counter()
    for s,a in P.items():
        for t,b in Q.items():
            for u in shuffle(s,t): add(out,u,a*b)
    return out
def br(P,Q):
    out=concat(P,Q)
    out.subtract(concat(Q,P))
    return out
def lists(U,V,op):
    K=op(U,V)
    G,H=op(U,K),op(V,K)
    A,B,C=op(U,G),op(V,G),op(V,H)
    return [[U,V],[K],[G,H],[A,B,C],[op(p,q) for p in (U,V) for q in (A,B,C)]]
def det(a):
    n=len(a)
    if n==1:return a[0][0]
    return sum((-1)**i*c*det([r[:i]+r[i+1:] for r in a[1:]]) for i,c in enumerate(a[0]) if c)
def test(rows,basis):
    mat=[[sum(x*v[s] for s,x in row.items()) for v in basis] for row in rows]
    d=det(mat)
    print('rows',mat,'det',d)
    assert d
    return d

x=Counter(x=1)
v=Counter(v=1)
w=concat(v,x)
def dx(a=0,b=0,c=0):
    p=Counter({'':1})
    for block,num in [(x,a),(v,b),(w,c)]:
        for _ in range(num):p=times(p,block)
    return concat(p,x)
tests=[[x,v],[w],[dx(c=1),dx(b=2)],[dx(1,0,1),dx(1,2),dx(b=3)],
       [dx(2,0,1),dx(2,2),dx(1,3),dx(b=4),dx(c=2),dx(0,2,1)]]
print('moment tests')
for rows,basis in zip(tests,lists(x,v,br)):test(rows,basis)

def chain(weights):
    p=Counter()
    for i in range(3):
        for k,b in zip('XYZ',weights):p['I'*i+k+k+'I'*(2-i)]=b
    return p
def pauli(P,Q):
    out=Counter()
    for s,a in P.items():
        for t,b in Q.items():
            exp=0
            r=''
            for i,j in zip(s,t):
                if i==j:r+='I'
                elif i=='I':r+=j
                elif j=='I':r+=i
                else:
                    r+=next(k for k in 'XYZ' if k not in (i,j))
                    exp+=1 if i+j in ('XY','YZ','ZX') else -1
            if exp%2:add(out,r,a*b*(1 if exp%4==1 else -1))
    return out
print('spin tests using the rows of Zhang and Cui')
names=['IIXX IIYY','IXYZ','IIXX IIYY','IXYZ IXZY IYXZ','IIXX IIYY IIZZ IXIX IYIY XYYX']
spin=lists(chain([4,-2,-2]),chain([-2,4,-2]),pauli)
ds=[test([Counter({s:1}) for s in row.split()],basis) for row,basis in zip(names,spin)]
assert ds==[12,12,5184,1504935936,-57508618497818867269632]
