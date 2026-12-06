"""Check exact chart identities, derive two pi, then replay projected crossings."""
from pathlib import Path
import json, sys, subprocess, hashlib
from fractions import Fraction as F
from verify_graph import DEFAULT, analyze, U, require

def atan(d,n):
    return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(n))

def serialize(d):
    lo=32*atan(5,24)-8*atan(239,25)
    hi=32*atan(5,25)-8*atan(239,24)
    require(lo*2**55//1==226375608064910088 and -(-hi*2**55//1)==226375608064910089,"tau")
    analyze(d)
    out=[]
    def row(*z):
        require(all(type(v) is int and -4*U < v < 4*U for v in z),"integer input")
        out.append(" ".join(map(str,z)))
    def frame(tag,f):
        o,u,v,_=f
        require(len(o)==len(u)==len(v)==3 and all(0<=x<U for x in o),"frame")
        row(tag,*o,*u,*v)
    for j,f in enumerate(d["section"]):
        frame(j,f)
        o,u,v,_=f
        require(o[0]+o[1]==U//4+j*U and u[0]==-u[1]>0 and u[2]==0
                and v[0]==v[1]==0 and v[2]>0,"section geometry")
    row(len(d["rectangles"]),len(d["links"]))
    for c in d["rectangles"]:
        j=c["patch"]
        frame(-1 if j is None else j,c["frame"])
        if j is None:
            continue
        o,u,v,_=c["frame"]
        z,a,b,_=d["section"][j]
        require(o[0]+o[1]==z[0]+z[1] and u[0]+u[1]==v[0]+v[1]==0,"plane")
        for i,r in ((0,a[0]),(2,b[2])):
            require(abs(o[i]-z[i])+abs(u[i])+abs(v[i])<r,"strict inclusion")
    for l in d["links"]:
        require(max(map(abs,l["shift"]))<=1 and len(l["return"])==2,"link")
        row(l["from"],l["to"],*l["shift"],l["orientation"],*l["return"])
    return "\n".join(out)+"\n"

if __name__=="__main__":
    raw=(Path(sys.argv[2]) if len(sys.argv)>2 else DEFAULT).read_bytes()
    data=json.loads(raw)
    result=serialize(data)
    subprocess.run([sys.argv[1],*sys.argv[3:]],input=result,text=True,check=True)
    print("SHA256",hashlib.sha256(raw).hexdigest())
