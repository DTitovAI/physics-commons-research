"""Eight independent photons. Two retained modes per pair, two detector outputs per edge."""
import json
from pathlib import Path
matrix=[]
for i in range(4):
    for sign in [1,-1]:
        row=[[[],[]] for j in range(8)]
        row[2*i]=[[2],[]]
        row[2*i+1]=[[2*sign],[]]
        matrix.append(row)
for i in range(4):
    for sign in [1,-1]:
        row=[[[],[]] for j in range(8)]
        j=(i+1)%4
        for idx,k in ((2*i,1),(2*i+1,1),(2*j,sign),(2*j+1,-sign)):
            row[idx]=[[0,k],[]]
        matrix.append(row)
out=dict(matrix=matrix,denominator=4,polynomial=[-2,0,1],interval=dict(lower=1,upper=2,bits=0))
path=Path(__file__).parent/'submission'
path.mkdir(exist_ok=True)
(path/'circuit.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
