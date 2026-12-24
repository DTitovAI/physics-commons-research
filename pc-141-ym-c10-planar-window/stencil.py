"""Enumerate the 112 selected edges and all common faces.
For each opposite-path pair, tile the difference of the two frames at
the insertion points by unit faces. Edges are signed directions +/-1..4.
"""
from collections import Counter, defaultdict
from itertools import combinations, product

origin = (0,)*4

def move(x,i):
    y = list(x)
    y[abs(i)-1] += 1 if i > 0 else -1
    return tuple(y)

def end(path):
    x = origin
    for i in path:
        x = move(x,i)
    return x

def reverse(path):
    return tuple(-i for i in reversed(path))

def key(x,i):
    return tuple(sorted((x,move(x,i))))

def select():
    rows = []
    h = (3,-3,4,-4)
    central = (1,2,-1,-2)
    for k,i in enumerate(central):
        rows.append(('C',central[:k],i))
    for k,i in enumerate(central):
        pre = central[:k]
        out = central[k-1]
        det = (out,i,-out)
        for j,d in enumerate(det):
            rows.append(('D',pre+det[:j],d))
    for k,i in enumerate(central):
        pre = central[:k]
        for j in h:
            rows.append(('T',pre+(j,),i))
    for k,i in enumerate(central):
        pre = central[:k]
        out = central[k-1]
        det = (out,i,-out)
        for j,d in enumerate(det):
            for a in h:
                rows.append(('K',pre+det[:j]+(a,),d))
        for a in h:
            rows.append(('R',pre+(a,a),i))
        for a,b in product((3,-3),(4,-4)):
            rows.append(('Q',pre+(a,b),i))
    return rows

def reduce_path(path):
    out = []
    for j in path:
        if out and out[-1]==-j:
            out.pop()
        else:
            out.append(j)
    while out and out[0]==-out[-1]:
        out = out[1:-1]
    return tuple(out)

def cost(path,maxcost=3):
    assert end(path)==origin
    front = {reduce_path(path)}
    for k in range(maxcost+1):
        if () in front:
            return k
        nxt = set()
        for w in front:
            for j,i in enumerate(w):
                v = w[j:]+w[:j]
                if abs(i)!=abs(v[1]):
                    nxt.add(reduce_path((v[1],i)+v[2:]))
        front = nxt
    return None

def test(rows):
    rank = {key(end(p),a):i for i,(_,p,a) in enumerate(rows)}
    assert len(rank)==len(rows)==112
    faces = defaultdict(list)
    for i,(_,p,a) in enumerate(rows):
        x = origin
        for j in p:
            assert rank.get(key(x,j),-1)<i
            x = move(x,j)
        b = min(x,move(x,a))
        m = abs(a)
        for j in range(1,5):
            if j==m:
                continue
            for y in (b,move(b,-j)):
                faces[y,tuple(sorted((m,j)))].append(i)
    counts, fixed = Counter(),Counter()
    for (x,(k,l)),indices in faces.items():
        word = (k,l,-k,-l)
        labels = sorted(rows[i][0] for i in indices)
        if 'C' in labels:
            fixed[''.join(labels)] += 1
        links = {}
        for j,s in enumerate(word):
            links[key(x,s)] = (j,s)
            x = move(x,s)
        for i,j in combinations(indices,2):
            g,p,a = rows[i]
            h,q,b = rows[j]
            t,s = links[key(end(p),a)]
            v,w = links[key(end(q),b)]
            sg = (1 if a==s else -1)*(1 if b==w else -1)
            typ = g+h
            if g==h and g!='C':
                counts[typ] += 1
                continue
            if g==h:
                assert sg==1
            else:
                assert sg==-1
            path = word if s==a else reverse(word)
            pos = path.index(a)
            path = path[pos:]+path[:pos]
            stop = path.index(b if sg==1 else -b)+(sg<0)
            here = cost(p+path[:stop]+reverse(q))
            there = cost(q+path[stop:]+reverse(p))
            assert here is not None and there is not None
            counts[typ+str(tuple(sorted((here,there))))] += 1
    return dict(sorted(fixed.items())),dict(sorted(counts.items()))


if __name__ == '__main__':
    rows = select()
    size = dict(Counter(g for g,p,a in rows))
    assert size == dict(C=4,D=12,T=16,K=48,R=16,Q=16)
    fixed, counts = test(rows)
    assert fixed=={'CCCC':1,'CDDD':4,'CT':16}
    assert counts=={'CC(0, 1)':6,'CD(0, 1)':12,'CT(0, 1)':16,'DD':16,
      'DK(0, 1)':48,'KK':64,'QQ':24,'RR':24,'TK(0, 1)':16,'TK(1, 2)':16,
      'TK(2, 3)':16,'TQ(0, 1)':16,'TQ(1, 2)':16,'TR(0, 1)':16,'TT':24}
    import json
    print(json.dumps(dict(edges=size,central=fixed,pairs=counts),sort_keys=True))
