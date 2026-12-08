"""Independent finite kernel / character check, without elimination or quotient rings."""
from collections import Counter
if not __debug__:
    raise RuntimeError('Enable assertions.')

def test(n):
    # Bit i of a row stores spin i. Generate the full field by the two recurrences.
    def x(r):
        return (r>>1) | ((r&1)<<(n-1))
    def y(r):
        return r^x(r)
    def z(r):
        return r^x(r)^x(x(r))
    def cycle(r,op):
        for j in range(n): r=op(r)
        return r
    seeds=[r for r in range(1<<n) if cycle(r,y)==r and cycle(r,z)==r]
    def orbit(r):
        rows=[]
        for k in range(n):
            cur=r
            for j in range(n):
                rows.append(cur)
                cur=y(cur)
            assert cur==r
            r=z(r)
        return rows
    if n in (8,9,16,17):
        assert seeds==[0]
        print('L =',n,': only the zero bit field')
        return
    assert n in (7,15)
    assert len(seeds)==(64 if n==7 else 4096)
    cols=[0]*(n*n)
    for ix,r in enumerate(seeds):
        rows=orbit(r)
        for k in range(n):
            for j in range(n):
                v=k*n+j
                assert rows[k*n+(j+1)%n]==y(rows[v])
                assert rows[((k+1)%n)*n+j]==z(rows[v])
                if rows[v]&1: cols[v]|=1<<ix
    assert all(bin(t).count('1')*2==len(seeds) for t in cols)
    # Check annihilation of local products under uniform kernel translations.
    cx=sum(((r>>1)&1)<<i for i,r in enumerate(seeds))
    cxx=sum(((r>>2)&1)<<i for i,r in enumerate(seeds))
    assert cols[0]^cx^cols[1]==0
    assert cols[0]^cx^cxx^cols[n]==0
    assert cols[0]!=cx
    # Independence of the pair difference gives a zero single-site overlap on
    # Haar average and each self-overlap 1 for the bare sign fields.
    hist=Counter(n**3-2*sum(bin(w).count('1') for w in orbit(s)) for s in seeds)
    assert sum(v*c for v,c in hist.items())==0 and hist[n**3]==1
    print('L =',n,':',len(seeds),'periodic fields; exact mean sign overlap 0, self 1')
for n in (7,8,9,15,16,17): test(n)
