import json,numpy as np
from pathlib import Path
o={}
for n,d in [(532,96),(743,128),(752,128),(812,132),(912,144),(972,128),(1382,170),(2000,200),(2832,240),(4352,285)]:
 z=np.load('lp%d-%d.npy'%(n,d));z[0]-=2.e-8
 a=[int(round(10**13*x)) for x in z]
 while a[-1]==0:a.pop()
 o[n]=a
 print(n,n*(n*a[0]-sum(a))//(2*10**7))
Path('generated-lower.json').write_text(json.dumps(o,indent=1)+'\n')
