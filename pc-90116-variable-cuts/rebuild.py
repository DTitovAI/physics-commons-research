"""Rebuild the exact submission in memory from the mask bits and integer cuts."""
from pathlib import Path
from hashlib import sha256
import json
if not __debug__:
    raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parent
a=json.loads((root/'design.json').read_bytes())
N=216
x,y=[0]+a['cuts'][:N],[0]+a['cuts'][N:]
for axis in (x,y):
    assert len(axis)==N+1 and all(h>l for l,h in zip(axis,axis[1:]))
bits=''.join(format(b,'08b') for b in bytes.fromhex(a['packed_mask']))
candidates=[(i,j) for i in range(N) for j in range(N) if (i+1)**2+(j+1)**2<=N*N]
assert len(candidates)<=len(bits)<len(candidates)+8
assert '1' not in bits[len(candidates):]
open_cells=[(i,j) for bit,(i,j) in zip(bits,candidates) if bit=='1']
assert len(open_cells)*4==N**2
rows=[]
for p in [1,-1]:
    for q in [1,-1]:
        for i,j in open_cells:
            rows.append(sorted([p*x[i],p*x[i+1]])+sorted([q*y[j],q*y[j+1]]))
body=(json.dumps(dict(version=2,kind='rectangles',rectangles=rows),separators=(',',':'))+'\n').encode()
assert body==(root/'submission/aperture.json').read_bytes()
print('reconstruction',len(body),sha256(body).hexdigest())
