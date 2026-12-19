"""Run in this directory with python3 -B check.py (Python 3.9+)."""
from itertools import product
import tiles


def chain(q, k, L):
    b = k-2
    first = {}
    checks = 0
    total = 0
    for word in product(range(q+1), repeat=L):
        x = [i for i,j in enumerate(word) for _ in range(j)]
        pref = [0]
        for j,t in enumerate(x):
            pref.append(pref[-1]+t-b*j)
        values = []
        for c in range(-b*len(x)-1, L+2):
            lo = min(s-j*c for j,s in enumerate(pref))
            dual = min(b*l*(l+1)//2 - sum(max(c+b*l-i,0)*n
                                         for i,n in enumerate(word))
                       for l in range(len(pref)))
            assert lo == dual
            values.append(lo)
        for a in range(L-k+1):
            key = (a, word[:a]+word[a+k:], len(x),sum(x))
            checks += key in first
            assert first.setdefault(key,values) == values
        total += 1
    print('capacity, range, L', q,k,L, 'words',total,'alternative edges tested',checks)


def moments(points):
    return tuple(sum(s*(1,x,y)[j] for x,y,s in points) for j in range(3))



def reenumerate():
    # Different implementation. Explore substitutions of any 3x3 subword
    # by another of identical moments, in a flood fill starting at each
    # still unvisited 4x4 word. Use raw coordinates and all replacements.
    moves = []
    for x0,y0 in product(range(2),repeat=2):
        windows = [(x0+x,y0+y) for x,y in product(range(3),repeat=2)]
        groups = {}
        for bits in product(range(2),repeat=9):
            pts = [(x,y,v) for (x,y),v in zip(windows,bits)]
            word = sum(v << (4*y+x) for x,y,v in pts)
            groups.setdefault(moments(pts),[]).append(word)
        table = {a:row for row in groups.values() for a in row}
        moves.append((max(table),table))
    visited = set()
    best = {}
    count = 0
    for start in range(65536):
        if start in visited:
            continue
        members = {start}
        todo = [start]
        while todo:
            a = todo.pop()
            for mask,table in moves:
                for b in table[a & mask]:
                    z = (a & ~mask) | b
                    if z not in members:
                        members.add(z)
                        todo.append(z)
        assert members.isdisjoint(visited)
        visited |= members
        count += 1
        n,x,y = moments([(i%4,i//4,(start>>i)&1) for i in range(16)])
        label = n-8,x-n-4,y-n-4
        if len(members) > len(best.get(label,())):
            best[label] = members
    assert len(visited) == 65536 and best == tiles.C
    print('Separate flood-fill component count',count,'selected components agree',len(best))


def interfaces():
    # Check actual simultaneous edits in global coordinates, also transposed.
    for t in range(4):
        for s in range(4):
            if abs(t-s) == 1:
                assert moments([(0,t,1),(1,t,-1),(1,s,-1),(2,s,1)]) == (0,0,0)
    tangent = [(3,1,-1),(3,2,1),(4,1,1),(4,2,-1)]
    normal1 = [(3,1,-1),(4,1,1),(4,2,1),(5,2,-1)]
    normal2 = [(4,1,-1),(3,1,1),(3,2,1),(2,2,-1)]
    for joint in [tangent,normal1,normal2]:
        for coords in [joint, [(y,x,s) for x,y,s in joint]]:
            assert moments(coords) == (0,0,0)
            assert all(max(a)-min(a) <= 2 for a in list(zip(*coords))[:2])
    print('Global charge, moments and interface support verified')


if __name__ == '__main__':
    print('Binary tile states',1 << 16,'labels used',len(tiles.zone),
          'smallest selected size in box',min(len(tiles.C[k]) for k in tiles.zone))
    reenumerate()
    tiles.test(False)
    tiles.test(True)
    interfaces()
    for args in [(1,3,7),(1,4,8),(1,5,8),(2,3,6),(2,4,5),(3,3,5)]:
        chain(*args)
    print('Finite checks passed. Limit arguments require mathematical review.')
