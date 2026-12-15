"""Reconstruct a boosted analyser using two signal splitters and DFTs of sizes 3 and 2."""
import json
from pathlib import Path
# t=sqrt(2)+sqrt(3). Work with numerators over 24.
matrix=[]
for w in range(3):
    def phase(power,real,imag_scaled):
        z=power%3
        if z==0: return [[2*u for u in real],[]]
        return [[-u for u in real],[u if z==1 else -u for u in imag_scaled]]
    def sig(k):
        # 12/sqrt(6)=2 sqrt(6)=t^2-5 and its product with sqrt(3) is 6 sqrt(2).
        return phase(k,[-5,0,1],[0,-27,0,3])
    C=phase(-w,[0,22,0,-2],[12])
    matrix.append([sig(0),sig(w),sig(0),sig(w),C])
for sign in [1,-1]:
    matrix.append([[[12*j],[]] for j in (1,sign,-1,-sign)]+[[[],[]]])
out=dict(matrix=matrix,denominator=24,polynomial=[1,0,-10,0,1],interval=dict(lower=3,upper=4,bits=0))
path=Path(__file__).parent/'submission'
path.mkdir(exist_ok=True)
(path/'circuit.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
