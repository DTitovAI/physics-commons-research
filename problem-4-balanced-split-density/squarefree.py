"""Other sharp endpoint for the same assumptions, with no split square."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cube import put, multiply, zero, step, it, D
def edge(g,d):
    h=step(g,d)
    return 1,[(g+(0,),'X'),(h+(0,),'Y'),(g+(1,),'XYZ'[d]),(h+(2,),'XYZ'[d])]
def build():
    V=[put((1,[(zero+(0,),'Z')]),site=zero)]
    E=[put(edge(zero,d),site=zero,dir='xyz'[d]) for d in D]
    S=[put(multiply([edge(zero,a),edge(step(zero,a),b),edge(step(zero,b),a),edge(zero,b)]))
       for a,b in it.combinations(D,2)]
    return dict(lattice='cubic',cell=[1,1,1],qubits_per_cell=3,vertex=V,edge=E,stabilizers=S)
if __name__=='__main__':
    out=Path(__file__).resolve().parent/'calibration'
    out.mkdir(exist_ok=True)
    (out/'encoding.json').write_text(json.dumps(build(),separators=(',',':'))+'\n')
