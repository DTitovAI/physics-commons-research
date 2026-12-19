"""Generate overlapping connector windows. This is NOT a benchmark submission."""
from pathlib import Path
from decimal import Decimal as D,getcontext
import sys,json
getcontext().prec=70
def reflected(z):return [z[0], format(-D(z[1]),'f')]
def fmt(x):return format(x,'.48f')
def link(path):
    doc=json.loads(Path('submission/certificate.json').read_text())
    X=doc['hsets'][0]
    Y=dict(name='Y',center=reflected(X['center']),u=reflected(X['s']),s=reflected(X['u']),segments=1)
    a,b=map(D,[X['u'][0],X['s'][0]])
    slope=-D(X['u'][1])/a
    c=D(X['center'][0])+(a-b)*20/21
    # Coordinate-axis distances of the four sides from the approximate fixed point.
    small,large=D(1)/21,D(41)/21
    A=[large*a,small*a,small*b,large*b]
    B=A[2:]+A[:2]
    H=[X,Y]
    edges=[]
    for begin,end,src,dst,n in [(A,B,'X','Y',11),(B,A,'Y','X',13)]:
        last=src
        for i in range(1,n):
            l,r,d,t=[u*(v/u)**(D(i)/n) for u,v in zip(begin,end)]
            e=(r-l)/2
            f=(t-d)/2
            u=(l+r)/2
            s=(d+t)/2
            label=src+str(i)
            H.append(dict(name=label,center=[fmt(c+e+f),fmt(slope*(f-e))],
                u=[fmt(u),fmt(-u*slope)],s=[fmt(s),fmt(s*slope)],segments=1))
            edges.append([last,label]);last=label
        edges.append([last,dst])
    doc.update(hsets=H,coverings=edges)
    path.mkdir(exist_ok=True)
    (path/'certificate.json').write_text(json.dumps(doc,indent=1)+'\n')
if __name__=='__main__':link(Path(sys.argv[1]))
