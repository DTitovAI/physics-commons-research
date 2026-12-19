"""Compare durations and exact stored energies. Local paths only."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
root=Path(sys.argv[1])
dest=Path(__file__).resolve().parent
def cost(a,old):
    x=a['ox']+a['oy']
    if old:assert len(x)==1024 and all((F(v)*2**24).denominator==1 for v in x)
    return F(a['T']),F(a['T'])*sum(F(v)**2 for v in x)/len(a['ox'])
for deg,times,names in [(90,['29.5','30','37.5','43.5'],['29.375']),
                        (180,['33.5','35.5','37.5','39.5'],['33.25','42N512'])]:
    tag='rx'+str(deg)+'_T'
    old=[cost(json.loads((root/(tag+t+'.json')).read_text()),True) for t in times]
    for u in names:
        a=json.loads((dest/(tag+u+'_opt.json')).read_text(),parse_float=str)
        T,E=cost(a,False)
        if u=='42N512':
            assert E+F(1,10)<min(e for _,e in old)
            assert T>max(t for t,_ in old)
        else:
            assert T<min(t for t,_ in old)
            assert E>max(e for _,e in old)
        print(tag+u,'T',float(T),'E',round(float(E),10),'old shortest T',float(min(t for t,_ in old)),
              'old minimum E',round(float(min(e for _,e in old)),10))
