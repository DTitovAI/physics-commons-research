"""Reconstruct the five complete seven-party certificates, without SAT."""
from pathlib import Path
import sys
import json
from stars import check_map, weights
from inflate import instructions, norm, verify_box, instance, transform


def region(g):
    return ''.join(chr(65+i) for i in range(7) if (g >> i) & 1)


def oriented(sets):
    return list(map(norm, sets)), sum(((g >> 7) & 1) << j for j,g in enumerate(sets))


def make(out):
    assert __debug__
    out.mkdir(exist_ok=True,parents=True)
    rows = []
    for tag in range(1,6):
        z = next(v for v in instructions() if v['seed'] == tag)
        verify_box(z)
        l,r = instance(z,1)
        left,fl = oriented(l)
        right,fr = oriented(r)
        f = [fr ^ transform(z,1,i ^ fl) for i in range(1<<len(left))]
        check_map(7,left,right,f)
        w = weights(7,left,right)
        assert len(w) == 126
        graphs = [[['s','ABCDEFGO'[i],v] for i,v in enumerate(u) if v] for u in w]
        name = 'split'+str(tag)
        size = 1 if len(right) <= 8 else 2
        (out/(name+'.map')).write_bytes(b''.join(t.to_bytes(size,'little') for t in f))
        (out/(name+'.json')).write_text(json.dumps({'graphs':graphs},separators=(',',':'))+'\n')
        rows.append(dict(name=name,lhs=[[region(m),1] for m in left],
                         rhs=[[region(m),1] for m in right],
                         map_file=name+'.map',graphs_file=name+'.json'))
        print(name,len(f),len(w))
    (out/'facets.json').write_text(json.dumps({'facets':rows},indent=1)+'\n')


if __name__ == '__main__':
    make(Path(sys.argv[1] if len(sys.argv)>1 else 'rebuilt'))
