"""Integer certificate for the two labelled graphs. Standard Python 3.9+."""
from itertools import product, combinations
from math import prod

widths = (2,2,2,3,3,3,3,3,4)
charges = (1,1,1,2,2,6,6,6,4)
weights = {8:11,16:3,3:12,5:4,6:4,288:10,320:15,384:15,56:5,224:1}
box = (0,1,-1, -1,0,1, 1,0,0, 1,0,0, 0,0,0, 0,1,0, -1,0,1, 1,0,0, 0,0,0)
offsets = [sum(widths[:j]) for j in range(9)]
def parity(n):
    return bin(n).count("1") % 2

def make():
    data = {}
    for t,w in weights.items():
        ii = [i for i in range(9) if t>>i&1]
        for v in product(*(range(1,1<<widths[i]) for i in ii)):
            x = sum(a << offsets[i] for a,i in zip(v,ii))
            y = w * prod(1 if parity(a) else -1 for a in v)
            if t in (56,224):
                a,b,c = v
                y *= 1-sum(box[9*i+3*j+k] for i,j,k in product(range(3),repeat=3)
                          if (a>>i)&(b>>j)&(c>>k)&1)
            assert x not in data
            if y: data[x] = y
    return data

def Q(x):
    return sum(q for q,s,b in zip(charges,offsets,widths)
               if ((x>>s)&((1<<b)-1))) - 2

def basis(rows):
    piv = {}
    out = []
    for v in rows:
        a = v
        while a:
            k = a.bit_length()-1
            if k not in piv:
                piv[k] = a
                out.append(v)
                break
            a ^= piv[k]
    return out

def coordinates(B,x):
    piv = {}
    for i,b in enumerate(B):
        j = 1<<i
        while b:
            k = b.bit_length()-1
            if k not in piv:
                piv[k] = b,j
                break
            v,t = piv[k]
            b ^= v
            j ^= t
    y = 0
    while x:
        v,t = piv[x.bit_length()-1]
        x ^= v
        y ^= t
    return y

def test_restrictions():
    # Independent finite checks of the two affine normal forms.
    for r in [3,4]:
        form = sum(1 << (2*j) for j in range(r))
        H = [x for x in range(256) if parity(x & (x>>1) & form)]
        assert len(H)==(112 if r==3 else 120)
        terms=[sum(1<<i for i in S) for k in range(3) for S in combinations(range(8),k)]
        # Restrict the 37 monomials through degree two to H.
        rank=len(basis(sum(1<<i for i,x in enumerate(H) if x&t==t) for t in terms))
        assert rank==36
        print("pairs, weight, quadratic restriction rank",r,len(H),rank)
    A=[x for x in range(64) if parity(x & (x>>1) & 21)]
    assert len(A)==28
    for k in range(4):
        for S in combinations(range(6),k):
            m=sum(1<<j for j in S)
            assert sum(x&m==m for x in A)%2==0
    assert sum((bin(x & (x>>1) & 21).count('1')-1)//2 for x in A)==1
    print("six-bit slice, cubic parities even, carry odd")

def check():
    assert __debug__
    test_restrictions()
    a = make()
    print("support, odd support, sum",len(a),sum(y%2 for y in a.values()),sum(a.values()))
    assert len(a)==720 and sum(a.values())%16==0
    assert all(Q(x)%8==0 for x in a)
    assert sum(w*Q(x) for x,w in a.items())%16==8
    base = min(a)
    B = basis(x^base for x in sorted(a))
    d = len(B)
    b = {coordinates(B,x^base):v for x,v in a.items()}
    assert len(a)==len(b) and 0 in b and all(1<<i in b for i in range(d))
    rows = sorted(set(b)-{0}-set(1<<i for i in range(d)))
    A1 = basis(rows)
    A2 = basis(v for v in rows if v not in A1)
    print("sites, rows, order, disjoint ranks", d,len(rows),d+len(rows),len(A1),len(A2))
    assert d==len(A1)==len(A2) and d+len(rows)==719
    # Transposed bit masks for moment evaluation, including the affine frame.
    columns = [sum(1<<k for k,x in enumerate(b) if x>>i&1) for i in range(d)]
    layers = [(w,sum(1<<k for k,x in enumerate(b) if b[x]==w)) for w in sorted(set(b.values()))]
    toggles = []
    def count(v): return bin(v).count("1")
    for j,div in enumerate((16,8,8,8,4,2)):
        num=0
        for S in combinations(range(d),j):
            v=(1<<len(b))-1
            for i in S:v &= columns[i]
            r=sum(w*count(v&u) for w,u in layers)
            assert r%div==0
            if j==2 and r%16:toggles.append(S)
            num+=1
        print("degree, required divisor, tests",j,div,num)
    z=sum(Q(base^B[i]^B[j])-Q(base^B[i])-Q(base^B[j])+Q(base) for i,j in toggles)
    print("changed edges, odd pairing",len(toggles),z%2)
    assert z%2
    print("PASS")
if __name__=='__main__':
    if not __debug__: raise SystemExit("Please enable assertions")
    check()
