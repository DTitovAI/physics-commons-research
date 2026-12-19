"""Separate continuum check. Python 3, python-flint 0.8.0. Run with assertions enabled."""
import json, sys
from pathlib import Path
from fractions import Fraction
from math import comb
from flint import arb,arb_mat,fmpq,fmpq_mat,ctx
if not __debug__: raise RuntimeError("Enable assertions")
ctx.prec=384
D=16
one=fmpq(1)
def rat(t):
    a=Fraction(t)
    return fmpq(a.numerator,a.denominator)
def basis(t):
    return [comb(D,k)*t**k*(1-t)**(D-k) for k in range(D+1)]
V=fmpq_mat([basis(fmpq(i,D)) for i in range(D+1)])
M=arb_mat(V.inv())
MT=M.transpose()
halves=[arb_mat(V.inv()*fmpq_mat([basis(fmpq(i+side*D,2*D)) for i in range(D+1)])) for side in [0,1]]
# v1.1 frontier, commit 42238be85a8a09bf992f4ee2364ffdc8175ff077.
refs={'rx90':{30:'17.316782',31:'15.88786',38:'15.178511',44:'13.282678'},
      'rx180':{34:'16.135333',36:'15.755871',40:'15.638937',42:'12.619626'}}
def propagator(S,t,z,l,passband,target):
    w=arb(1)
    x=y=h=arb(0)
    steps=[]
    for k,(a,b) in enumerate(S[:len(S)//2]):
        u,v=l*a,l*b
        if not k and z==0: steps.append((arb(1),arb(0),arb(0),arb(0)))
        else:
            r=(u*u+v*v+z*z).sqrt()
            assert r>0
            s,c=(r*t).sin_cos()
            s=s/r
            steps.append((c,s*u,s*v,s*z))
    for c,u,v,d in steps+steps[::-1]:
        w,x,y,h=(c*w-u*x-v*y-d*h,c*x+u*w+v*h-d*y,c*y-u*h+v*w+d*x,c*h+u*y-v*x+d*w)
    if passband: return (x if target=='rx180' else (w+x)/arb(2).sqrt(),)
    return x,y
def certify(A,err,level=0):
    if len(A)==1:
        b=A[0].entries()
        if all(x>pass_goal+err for x in b) or all(x < -pass_goal-err for x in b):return 1
    else:
        cutoff=((1-stop_goal**2).sqrt()-err)
        assert cutoff>0
        if all(x*x+y*y<cutoff**2 for x,y in zip(A[0].entries(),A[1].entries())):return 1
    assert level<18,('subdivision failed',level)
    return sum(certify([(H*a if level%2==0 else a*H.transpose()) for a in A],err,level+1) for H in halves)
extra={'rx90_T29.375_opt.json':('rx90','29.375',292,30),
       'rx180_T33.25_opt.json':('rx180','33.25',352,34),
       'rx180_T42N512_opt.json':('rx180','42',512,42)}
def check(p):
    global pass_goal,stop_goal
    bonus=p.name in extra
    pass_goal=arb('0.997002' if bonus else '0.99704')
    stop_goal=arb('0.995002' if bonus else '0.99504')
    a=json.loads(p.read_text(),parse_float=str)
    T=rat(a['T'])
    n=len(a['ox'])
    target=a['target']
    assert T>0 and n==len(a['oy']) and 16<=n<=512 and n%2==0
    if bonus:
        name,duration,count,ref=extra[p.name]
        assert name==target and rat(duration)==T and n==count
    else:
        assert T==int(T) and p.name==target+'_T'+str(int(T))+'_opt.json'
        assert n==(128 if T in [30,31] else 160)
        ref=int(T)
    S=list(zip(map(rat,a['ox']),map(rat,a['oy'])))
    assert S[0]==(0,0) and S==S[::-1]
    dt=T/n
    P=[x*x+y*y for x,y in S]
    assert max(P)<=1 and max((x-u)**2+(y-v)**2 for (x,y),(u,v) in zip(S,S[1:]))<=100*dt**2
    E=dt*sum(P)
    old=rat(refs[target][ref])
    assert T<=ref and E+fmpq(1,10)<old
    if bonus and n==512:
        assert E+fmpq(1,10)<fmpq(54405834220154065,4503599627370496)
    S=[(arb(x),arb(y)) for x,y in S]
    cache={}
    leaves=[0,0]
    for mode,(low,high,K) in enumerate([(0,55,2),(130,320,7)]):
        w=fmpq(high-low,100*K)
        e=fmpq(15,100)
        err=((T*w/(2*D))**(D+1)+2**D*(T*e/(2*D))**(D+1))/(D+1)
        assert err<fmpq(1,10**7)
        for g in range(K):
            for h in range(2):
                table=[]
                for i in range(D+1):
                    z=fmpq(low,100)+w*(g+fmpq(i,D))
                    for j in range(D+1):
                        l=fmpq(85,100)+e*(h+fmpq(j,D))
                        if (z,l) not in cache:
                            cache[z,l]=propagator(S,arb(dt/2),arb(z),arb(l),mode==0,target)
                        table.append(cache[z,l])
                B=[M*arb_mat(D+1,D+1,list(vals))*MT for vals in zip(*table)]
                leaves[mode]+=certify(B,arb(err))
    print(p.name,'N',n,'E',round(float(arb(E)),9),'saving',round(float(arb(old-E)),9),
          'nodes',len(cache),'leaves',*leaves,'OK',flush=True)
if __name__=='__main__':
    paths=sorted(Path('.').glob('*_opt.json')) if not sys.argv[1:] else list(map(Path,sys.argv[1:]))
    if not sys.argv[1:]:assert len(paths)==11
    for p in paths:check(p)
    print('Passed',len(paths),'files. Thresholds for matched / additional pulses: 0.99704 / 0.997002 and 0.99504 / 0.995002.')
