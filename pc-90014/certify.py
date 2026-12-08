"""Verify a dyadic protocol with a compiled residual.cpp. Uses only the standard library."""
import sys, json, math, subprocess, hashlib
from fractions import Fraction as F
from pathlib import Path
Q=1<<38
S=1<<52
def require(ok):
    if not ok:raise ValueError('failed input or verification check')
def ceilroot(x):
    s=math.isqrt(x)
    return s+(s*s!=x)
def payload(raw):
    obj=json.loads(raw)
    require(obj==json.loads(raw,parse_float=F))
    require(set(obj)=={'slabs'} and len(obj['slabs'])==100)
    rows=[]
    for f in obj['slabs']:
        require(set(f)=={'cos','sin'})
        for m in f.values():
            require(len(m)==9 and all(len(row)==9 for row in m))
        E=0
        for p in range(-4,5):
            for q in range(-4,5):
                a,b=[F(f[k][4+p][4+q])*Q for k in ('cos','sin')]
                require(a.denominator==b.denominator==1)
                if p<0 or (p==0 and q<=0):
                    require(a==b==0)
                else:
                    E+=(a*a+b*b)*(p*p+q*q)**2
                    rows.append('%d %d\n'%(int(a),int(b)))
        require(E<=2*Q**2)
    return ''.join(rows)
def bound(raw,exe,K):
    require(8<=K<=192)
    res=subprocess.run([str(Path(exe).resolve()),str(K)],input=payload(raw),capture_output=True,text=True,check=True)
    vals=list(map(int,res.stdout.split()))
    require(len(vals)==8801 and min(vals)>=0)
    # All norms include both signs. Normalize by the initial H^{-1} norm 1/sqrt(2).
    final=2*ceilroot(2*vals[-1])
    error=sum(ceilroot(2*t) for t in vals[:-1])
    den=2*S
    cap=((final+error)*10**12+den-1)//den
    print('submission sha256',hashlib.sha256(raw).hexdigest())
    print('K',K,'steps',800,'order',10,'defects',len(vals)-1)
    print('integer transcript sha256',hashlib.sha256(res.stdout.encode()).hexdigest())
    print('normalized terminal and defect upper numerators',final,error,'denominator',den)
    print('rigorous M upper bound %d.%012d'%divmod(cap,10**12))
    return F(cap,10**12)
if __name__=='__main__':
    bound(Path(sys.argv[1]).read_bytes(),sys.argv[2],int(sys.argv[3]))
