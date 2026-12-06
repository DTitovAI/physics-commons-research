"""Integral generator checks and worked examples for PC-5462. Python 3.9+."""
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Please enable assertions")

# Each cycle carries the coefficients of successive images of its first vector.
# A negative cycle gives a coinvariant of order two and no invariant.
def cycles(h, a, ideal):
    b = h//2 if ideal else h
    assert not ideal or h % 2 == 0
    todo = set(range(b))
    out = []
    while todo:
        j = min(todo)
        item, s = {}, 1
        while j in todo:
            item[j] = s
            todo.remove(j)
            q, j = divmod((j+a) % h, b)
            if q:
                s = -s
        assert j == min(item)
        out.append((item, s))
    return out


def basis(h, a, ideal, odd, base):
    if not base and odd:
        return []
    return [(v, 0 if s == 1 else 2) for v,s in cycles(h, a if base else 0, ideal)
            if odd or s == 1]


def euler_matrix(h, a, ideal, odd, base):
    # Restrict a sign suspension to zero. The target has 'ideal' sign parity.
    src = basis(h, a, not ideal, odd, base)
    dst = basis(h, a, ideal, odd, base)
    mat = []
    for v, order in src:
        b = [0]*h
        for j,s in ([(min(v),1)] if odd else v.items()):
            if ideal:
                b[j % (h//2)] += s if j < h//2 else -s
            else:
                b[j] += s
                b[j+h//2] -= s
        col = []
        for w, mod in dst:
            if odd:
                k = sum(t*b[j] for j,t in w.items())
            else:
                k = b[min(w)]
                assert all(b[j] == t*k for j,t in w.items())
            if mod:
                k %= mod
            assert not order or (not k or mod == 2)
            col.append(k)
        mat.append(col)
    return mat, src, dst


def sizes(B):
    return (sum(o==0 for _,o in B), sum(o==2 for _,o in B))


def add(A,B):
    return tuple(a+b for a,b in zip(A,B))


def fmt(A):
    return '+'.join((name if a == 1 else f'{name}^{a}')
                    for name,a in zip(('Z','(Z/2)'),A) if a) or '0'


def block(h,a,l,b,base,wr,wi):
    odd, ideal = l%2, b%2
    P = sizes(basis(h,a,ideal,odd,base))
    def line(w):
        return sizes(basis(h,a,ideal ^ w, odd ^ (1-w),base))
    if wr or wi:
        cols,src,dst = euler_matrix(h,a,ideal,odd,base)
        assert sizes(dst) == P and sizes(src) == line(1)
        if ideal:
            # A trivial target is included. Otherwise every unit vector is hit up to sign.
            for j in range(len(dst)):
                assert any(abs(v[j]) == 1 and sum(map(abs,v)) == 1 for v in cols)
            Q = (0,0)
        else:
            support = set()
            for v in cols:
                if not any(v):
                    continue
                nz = {j for j,x in enumerate(v) if x}
                assert len(nz)==2 and sorted(v[j] for j in nz)==[-1,1]
                assert support.isdisjoint(nz)
                support.update(nz)
            Q = (P[0]-len(support)//2,0)
    else:
        Q = P
    return line(wr), line(wi), P, Q


def check():
    tests = 0
    for h in range(2,65,2):
        for a in range(h):
            d = gcd(a,h)
            for l,b in product(range(2),repeat=2):
                _,_,P,Q = block(h,a,l,b,True,1,1)
                if (h//d)%2:
                    expected = ((d//2,0),(0,0)) if b else ((d,0),(d//2,0))
                else:
                    expected = ((0,d*l),(0,0)) if b else ((d,0),(d,0))
                assert (P,Q)==expected
                tests += 1
    print(f"{tests} cyclic blocks checked using signed permutations, invariant sums and integral coinvariants.")


def mul(g,x):
    return (1 if x>0 else -1)*g[abs(x)-1]


def orbit_blocks(g,n):
    # g lists signed destinations of the positive coordinate vectors, indexed from 1.
    assert sorted(map(abs,g)) == list(range(1,len(g)+1))
    for i in range(1,len(g)+1):
        j = i
        for _ in range(n):
            j = mul(g,j)
        assert j == i
    todo = set(range(1<<len(g)))
    while todo:
        mask = min(todo)
        S = {j+1 for j in range(len(g)) if mask>>j&1}
        c = {i:i for i in S}
        period = 0
        while True:
            todo.remove(sum(1<<(abs(j)-1) for j in c.values()))
            period += 1
            c = {i:mul(g,j) for i,j in c.items()}
            if set(map(abs,c.values())) == S:
                break
        assert n%period == 0
        # Product of signs on each cycle determines the real roots of x^len-sign.
        l=b=0
        while S:
            j = min(S)
            k,sgn,length = j,1,0
            while k in S:
                S.remove(k)
                length += 1
                sgn *= 1 if c[k]>0 else -1
                k = abs(c[k])
            assert k == j
            l += int(sgn==1)
            b += int(sgn==(-1)**length)
        yield n//period,period,l,b


def report(label,n,g,a):
    base = a is not None
    for c,k in product([1,-1],repeat=2):
        total = [(0,0)]*4
        for h,r,l,b in orbit_blocks(g,n):
            t = int(k**r < 0)
            A = block(h,a or 0,l+1-t,b+t,base,int((c*k)**r<0),int(c**r<0))
            total = [add(x,y) for x,y in zip(total,A)]
        print(label, ('+' if c>0 else '-')+('+' if k>0 else '-'),
              *map(fmt,total))
        if label in ('4_1','4_3'):
            assert total[-1] == (2 if k>0 else 0,1)
        if label=='glide' and (c,k)==(-1,1):
            assert total == [(1,1),(1,1),(1,1),(1,0)]


if __name__ == '__main__':
    check()
    print("setting (c,kappa) Lr Li P intrinsic")
    report('mirror',2,(-1,2),None)
    report('half-turn',2,(-1,-2,3),None)
    report('exchange',2,(2,1),None)
    report('glide',2,(-1,),1)
    report('2_1',2,(-1,-2),1)
    for m in range(4):
        report('4_'+str(m),4,(2,-1),m)
