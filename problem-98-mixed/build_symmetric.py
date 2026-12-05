"""Rebuild the certified unrestricted mixed cell at g=567661/1000000."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from certificate import make


def record():
    a,b,t,g=map(lambda x:F(x,1000000),(144627,32994,259308,567661))
    names=[['q',i] for i in range(4)]+[['p',0,1,0],['p',1,4,3],['p',1,5,3],
                                      ['v',1,3,2],['p',2,1,1]]
    coeff=[a,1-2*a-b,a,b,t,g-t,g-t,F(9,100),t]
    data=dict(points=[[0,-1,0],[0,0,0],[0,1,0],[0,0,1]],extra=[[0,1,0],[1,0,0]],
              operators=names,weights=[float(x) for x in coeff])
    return data,g


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    a=p.parse_args()
    data,g=record()
    cert=make(data,g)
    a.output.write_text(json.dumps(cert,separators=(',',':'))+'\n')
