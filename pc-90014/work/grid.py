import math,sys,json,numpy as np
from pathlib import Path
import re,decimal
Q=1<<38
def export(path,file):
    half=[(p,q) for p in range(5) for q in range(-4,5) if p or q>0]
    x=np.load(path).reshape(100,2,40)
    slabs=[]
    for s in x:
        z=s/np.linalg.norm(s)
        s0=np.zeros((2,9,9))
        en=0
        for j,(p,q) in enumerate(half):
            k=p*p+q*q
            a,b=[int(round(float(y)*math.sqrt(2)*Q*(1-2**-29)/k)) for y in z[:,j]]
            en+=(a*a+b*b)*k*k
            s0[:,4+p,4+q]=a/Q,b/Q
        assert en<=2*Q**2
        slabs.append({'cos':s0[0].tolist(),'sin':s0[1].tolist()})
    tokens=json.dumps(dict(slabs=slabs),separators=(',',':'))
    def exact(m):
        return format(decimal.Decimal.from_float(float(m.group())), 'f')
    data=re.sub(r'-?[0-9]+(?:[.][0-9]+)?(?:[eE][+-]?[0-9]+)?',exact,tokens)
    Path(file).write_text(data+'\n')
if __name__=='__main__':export(*sys.argv[1:])
