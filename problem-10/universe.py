"""Finite reduction for this family of terminal cut functions, with exact uncrossing."""
from itertools import combinations
from pathlib import Path
import json

TERM = 'ABCDEFO'
FULL = (1 << len(TERM))-1
ROOT = Path(__file__).resolve().parent
RAYS = (110, 145, 146, 168, 180, 181)

def require(ok, what):
    if not ok:
        raise ValueError(what)

def bits(mask):
    while mask:
        unit = mask & -mask
        yield unit.bit_length()-1
        mask ^= unit

def targets(path, ray):
    # Optional local comparison with the task input, not needed by the proof.
    entry = json.loads(Path(path).read_text())['by_subset'][str(ray)]
    h = [0]*128
    for s, val in entry.items():
        j = sum(1 << TERM.index(ch) for ch in s)
        h[j] = h[FULL^j] = val
    return h

def functions(edges):
    """Independent finite upper-bound check by enumerating every bulk placement."""
    labels = sorted({i for a,b,w in edges for i in (a,b)}-set(TERM))
    require(len(labels)<=15, 'this small witness is too large to enumerate')
    names = list(TERM)+labels
    e = [(names.index(s), names.index(t), w) for s,t,w in edges]
    require(all(s!=t and type(w) is int and w>0 for s,t,w in e), 'edge')
    require(len({tuple(sorted((s,t))) for s,t,w in e})==len(e), 'parallel edges')
    h = [0]*128
    for i in range(1,64):
        def val(m):
            return sum(w for a,b,w in e if (m>>a ^ m>>b)&1)
        h[i] = h[i^FULL] = min(val(i | (x<<7)) for x in range(1 << len(labels)))
    return h

def universe(h, limit=800):
    """Return signature names, certified tight cut masks and surviving unordered pairs."""
    require(len(h)==128 and h[0]==0 and all(h[m]==h[m^FULL] for m in range(128)), 'symmetry')
    singles = [1<<i for i in range(7)]
    usual = singles[:]
    special = []
    for size in (2,3):
        for items in combinations(singles, size):
            j = sum(items)
            total = sum(h[i] for i in items)
            if h[j]==total:
                usual.append(j)
            else:
                require(size==3 and h[j]<total, 'unexpected pair or triple')
                special.append(j)
    signatures = []
    for s in range(1<<len(special)):
        if all(special[i]&special[j] for i,j in combinations(bits(s), 2)):
            signatures.append(s)
    names = list(TERM)+['x'+str(s) for s in signatures]
    full = (1 << len(names))-1
    tight = usual + [cut+sum(1<<(7+k) for k,s in enumerate(signatures) if s>>j&1)
                     for j,cut in enumerate(special)]+[0]
    tight += [full^m for m in tight]
    seen = set(tight)
    nb = [full^(1<<i) for i in range(len(names))]
    # The limit only controls how many true implications we use.
    # We do not need to exhaust the closure.
    for i,x in enumerate(tight):
        if i>limit:
            break
        for j in range(i):
            y = tight[j]
            if h[x&FULL]+h[y&FULL]!=h[(x&y)&FULL]+h[(x|y)&FULL]:
                continue
            a, b = x&~y, y&~x
            if not a or not b:
                continue
            for v in bits(a):
                nb[v] &= ~b
            for v in bits(b):
                nb[v] &= ~a
            for m in (x&y, x|y):
                if m not in seen:
                    tight.extend([m, full^m])
                    seen.update((m, full^m))
    # A component with no terminal may always be deleted.
    reached = FULL
    for i in range(len(names)):
        old = reached
        for v in bits(old):
            reached |= nb[v]
        if reached==old:
            break
    edges = [(a,b) for a,b in combinations(range(len(names)), 2)
             if (nb[a]>>b)&1 and (reached>>a)&1]
    return names,tight,edges

def crossing(edges, mask):
    return tuple(j for j,(a,b) in enumerate(edges) if (mask>>a ^ mask>>b)&1)
