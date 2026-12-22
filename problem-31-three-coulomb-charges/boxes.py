from decimal import Decimal as D, getcontext
from pathlib import Path
import json
getcontext().prec=72
def make(k,coords,qs,seeds):
    def gradH(x,y):
        a=b=c=d=e=D(0)
        for (i,j),q in zip(coords,qs):
            u,v=x-D(i),y-D(j)
            r=u*u+v*v
            z=D(q)/r/r.sqrt()
            a-=u*z
            b-=v*z
            c+=z*(3*u*u/r-1)
            d+=z*3*u*v/r
            e+=z*(3*v*v/r-1)
        return a,b,c,d,e
    boxes=[]
    for start in seeds:
        x,y=map(D,start.split())
        for _ in range(12):
            a,b,c,d,e=gradH(x,y)
            J=c*e-d*d
            x,y=x-(a*e-b*d)/J,y-(b*c-a*d)/J
        a,b,c,d,e=gradH(x,y)
        assert abs(a)+abs(b)<D('1e-55')
        print(k,format(x,'.14f'),format(y,'.14f'),'saddle' if c*e<d*d else 'minimum',format(c*e-d*d,'.8E'))
        boxes.append([format(x,'.40f'),format(y,'.40f'),'0','0.'+'0'*19+'1'])
    return dict(name=k,charges=[dict(q=q,pos=p+['0']) for p,q in zip(coords,qs)],boxes=boxes)
base=[['-1','0'],['1','0']]
data=[make('positive',base+[['0.01','1.75']],['1','1.01','0.999'],['-.015 .605','-.260 .741','-.004 .235','.287 .758']),
      make('mixed',base+[['0.001','1']],['1','1.001','-3.2'],['-1.60 -2.63','.001 -2.16','.0002 -1.49','1.598 -2.63'])]
p=Path('submission');p.mkdir(exist_ok=True)
(p/'configs.json').write_text(json.dumps({'configs':data},indent=2)+'\n',encoding='ascii')
