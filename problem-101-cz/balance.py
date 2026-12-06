"""Distribute residual margins by adding an affine function per time cell."""
from audit_lower import *
def balance(doc):
    sep,parts=certify(doc,measure=True)
    knots=[F(*p) for p in doc["knots"]]
    H=knots[-1]
    h=[b-a for a,b in zip(knots,knots[1:])]
    money=sep+sum(u*v for u,v in zip(h,parts[::2]))+sum(parts[1::2])
    print("unallocated exact margin (display)",float(money),flush=True)
    need(money>0)
    amount=money/(H+len(h))
    offset=0
    for j,cell in enumerate(doc["cells"]):
        slope=((parts[2*j]-amount)*D*h[j]).__floor__()
        changes={'0'*11:offset,'0'*10+'1':slope}
        terms=cell["value"]["terms"]
        for t in terms:
            t[1]+=changes.pop(t[0],0)
        terms.extend([m,v] for m,v in changes.items())
        terms[:]=[t for t in terms if t[1]]
        if j+1<len(h):
            offset+=slope+((parts[2*j+1]-amount)*D).__floor__()
    eta=F((amount*D).__floor__()-2*len(h),D)
    need(eta>0)
    doc["margin"]=[eta.numerator,eta.denominator]
    return doc
if __name__=="__main__":
    p=Path(sys.argv[1])/"certificate.json"
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    doc=balance(json.loads(p.read_text()))
    (out/"certificate.json").write_text(json.dumps(doc,separators=(",",":"))+"\n")
