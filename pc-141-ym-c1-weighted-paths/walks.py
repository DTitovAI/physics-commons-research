"""Local check. Darts are pairs (tail, outgoing code). See Zhang, Appendix B."""
from collections import defaultdict
import json
from pathlib import Path

def axis(x,g):
    b = 2*(1-g)
    return 2*g + ((x[b]+x[b+1]) & 1)

def shift(x,d,n):
    return x[:d]+(x[d]+n,)+x[d+1:]

def rev(x,g,j):
    d = axis(x,g)
    if j < 2:
        return shift(x,d^1,1-2*j),g,j^1
    s,t = divmod(j-2,2)
    w = shift(x,d,s)
    return shift(w,axis(w,1-g),-t),1-g,2+2*t+s

def advance(row):
    # All arriving darts minus the single forbidden predecessor.
    incoming = defaultdict(int)
    back = {}
    for (x,g,j),n in row.items():
        y,h,k = rev(x,g,j)
        assert (y,h,k) not in back
        back[y,h,k] = n
        incoming[y,h] += n
    nxt = {}
    for (y,h),n in incoming.items():
        for k in range(6):
            m = n - back.get((y,h,k),0)
            if m:
                nxt[y,h,k] = m
    return nxt

def collapse(row,code=None):
    # Fixed parity and terminal type are retained until all four eliminations.
    if code is None:
        data = {(x,(g,j)+tuple(i%2 for i in x)):n for (x,g,j),n in row.items()}
    else:
        data = {(x,()):n for (x,g,j),n in row.items() if (g,j)==(0,code)
                and all(i%2==0 for i in x)}
    for _ in range(4):
        lines = defaultdict(list)
        for (x,key),n in data.items():
            lines[x[1:],key].append((x[0],n))
        data = {}
        for key,line in lines.items():
            if code is not None:
                stop = max(abs(i) for i,n in line)
                best = sum(n for i,n in line if i==0)
                for period in range(4,stop+1,2):
                    best = max(best,sum(n for i,n in line if i%period==0))
            else:
                stop = max(line)[0]-min(line)[0]
                best = max(n for i,n in line)
                for period in range(4,stop+1,2):
                    group = defaultdict(int)
                    for i,n in line:
                        group[i%period] += n
                    best = max(best,max(group.values()))
            if best:
                data[key] = best
    return max(data.values(),default=0)

def paths(m=16):
    x0 = (0,0,0,0)
    results = {}
    for j in (0,2):
        row = {(x0,0,j):1}
        for l in range(1,m+1):
            row = advance(row)
            assert sum(row.values()) == 5**l
            if l%2 or l==2:
                assert row.get((x0,0,j),0)==0
                continue
            diag = collapse(row,j)
            top = collapse(row) if l in (12,m) else None
            print(j,l,len(row),row.get((x0,0,j),0),diag,top,flush=True)
            results[f'{j}-{l}'] = [diag,top]
    return results

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    r = paths()
    for j,diag in [(0,[1,29,361,7764,181857]),(2,[1,28,369,7908,182289])]:
        assert [r[f'{j}-{l}'][0] for l in range(4,13,2)]==diag
        assert r[f'{j}-12'][1]==193583
    Path(__file__).with_name('walks.json').write_text(json.dumps(r,indent=2)+'\n')
