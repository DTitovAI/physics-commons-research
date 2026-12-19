"""Recompute from the integer NINE in Yu, #3599 (source in README)."""
import mpmath as m
import contact as c
import json
from pathlib import Path
import numpy as np
m.mp.dps=96
q=[[m.mpf(x) for x in row.split()] for row in Path("input.txt").read_text().splitlines()]
base=[[y/m.sqrt(sum(x*x for x in row)) for y in row] for row in q]
w,E=c.init(np.array(base,dtype=float).tolist())
w=[m.mpf(float(a)) for a in w]
for j in range(6):
    F,J=c.assemble(base,w,E)
    print(j,m.nstr(max(map(abs,F)),5))
    w=list(m.matrix(w)-m.lu_solve(m.matrix(J),m.matrix(F)))
def fmt(x):return m.nstr(x,66)
b=[base[0]]+[c.mul(a,[1]+w[3*i:3*i+3]) for i,a in enumerate(base[1:])]
print('r',fmt(m.sqrt(w[24])/(2-m.sqrt(w[24]))))
out=dict(edges=E,q=[list(map(fmt,a)) for a in b],t=fmt(w[24]),mu=list(map(fmt,w[25:])))
Path('witness.json').write_text(json.dumps(out,indent=2)+'\n')
