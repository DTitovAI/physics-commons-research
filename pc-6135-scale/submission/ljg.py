"""Untruncated shifted Lennard-Jones-Gauss contact test for PC-6135. See shifted.md.
Supply the pinned #12139 verify.py as first argument. The default is
the 60-digit audit. The --coarse argument reruns at 55 digits.
Standard-library Python only. All decisions use integer endpoints.
"""
from hashlib import sha256
from pathlib import Path
from importlib import util
import sys
file = Path(sys.argv[1])
if sha256(file.read_bytes()).hexdigest() != "a3699bf107317e08387bfe7b5621c36ee619114e99e5582465f9fdbca12638df":
    raise ValueError("Expected the pinned #12139 verify.py.")
if not __debug__ or sys.argv[2:] not in ([],["--coarse"]):
    raise ValueError("Run without optimization. Only --coarse is optional.")
if "--coarse" not in sys.argv:
    sys.argv.append("--audit")
spec=util.spec_from_file_location("pinned_ljg",file)
v=util.module_from_spec(spec)
spec.loader.exec_module(v)
I,B=v.I,v.B
args=v.system()
v.product_tests(*args)
H=v.colmap(args[-1])
tab=v.tables(*args[:-1],H)
print("digits",len(str(B))-1, "grid", v.GRID, flush=True)
assert (v.GRID,B) in ((32,10**60),(16,10**55))
assert v.nodes[:10]==[1,3,4,7,9,12,13,16,19,21]
assert v.nodes[10]==25 and len(tab)==23*v.GRID and v.NC==20
from functools import lru_cache
from math import isqrt
def root(s):
    assert s.l>=0
    return I(isqrt(B*s.l),isqrt(B*s.h)+1)

def sq(t):
    s=t*t
    return I(max(s.l,0),s.h)

def F(d,r,s,j=0,weight=0):
    # j-th derivative of the weighted, shifted attractive term, s is squared distance
    z=root(s)
    y=d*z-r
    f=-v.enclose_exp(weight*s-25*sq(y))/3
    if j==0:return f
    u=weight-25*d*y/z
    if j==1:return u*f
    return (sq(u)-25*d*r/(2*s*z))*f

q4=v.power_sums(I(4))[2]/6
q8=v.power_sums(I(8))[2]/6
h=I(1)/2/q8
assert 0<h.l<=h.h<=B//2
@lru_cache(256)
def head(dl,du,rl,ru):
    d,r=I(dl,du),I(rl,ru)
    # n=3,4 have multiplicity six. Positive tail starts at n=7.
    tail=3*F(d,r,I(3),1)+4*F(d,r,I(4),1)+I(0,B//10**17)
    p=F(d,r,I(1),1)+tail
    assert p.h<0
    # max_{y>=0} y*exp(-25*y*y) = 1/sqrt(50*exp(1)), exp(1)>2.7
    assert 25**2*25**2 < (18*3)**2*135
    p=I(max(-18*B//25,p.l),p.h)
    assert p.l<=p.h
    k=(p-4)/4/q4
    a=h+k+F(d,r,I(1))
    # use the exact pressure cancellation to enclose W'(1)
    b=8*h*(q8-1)+4*k*(q4-1)-tail
    x=[a,b]
    for n in v.nodes[1:10]:
        A=h*v.enclose_exp(v.tau*n-8*(n-1))
        D=k*v.enclose_exp(v.tau*n-4*(n-1))
        x.extend((A+D+F(d,r,I(n),0,v.tau),-8*A-4*D+F(d,r,I(n),1,v.tau)))
    ok=(-3*B<=k.l<k.h<0 and -18*B<=25*p.l<=25*p.h<0
        and v.norm_ok((None,a,b,None,x),H))
    return ok,d,r,k,x
@lru_cache(32000)
def expair(l,u,j):
    s=I(l,u)
    return tuple(v.enclose_exp((v.sig-t)*(s-1)+v.sig)*v.power(v.sig-t,j) for t in (8,4))
def real(d,r,k,s,j):
    a,z=expair(s.l,s.h,j)
    return h*a+k*z+F(d,r,s,j,v.sig)

steps=[v.loc(j) for j in range(46*v.GRID)]
errors=[v.error_constants(j) for j in range(len(steps))]
def proof(box,todo,depth=0):
    ok,d,r,k,x=head(*box)
    if not ok:
        bad=todo
    else:
        bad=[]
        @lru_cache(512)
        def curv(side,t):
            lo,hi,mid,_=steps[t]
            v.ERR=errors[t]
            m=v.project(tab[t//2][side],x)
            z=v.pv(m,I(lo,hi)-mid,2)
            return (z if side else real(d,r,k,I(lo,hi),2)-z).l>0
        for side,j in todo:
            lo,hi,mid,touch=steps[j]
            v.ERR=errors[j]
            m=v.project(tab[j//2][side],x)
            def q(s,n):
                z=v.pv(m,s-mid,n)
                return z if side else real(d,r,k,s,n)-z
            def good(l,u):
                a=I(l,u)
                if side and l==0 and q(a,1).l>0:return True
                if q(a,0).l>0:return True
                if l==0 and not side:return False
                # Try curvature on the entire segment to the nearest exact double zero.
                n=(l+u+B)//(2*B)
                if n in v.nodes and l>=n*B-B//4 and u<=n*B+B//4:
                    near=True
                    for t in range(min(j,2*n*v.GRID),max(j+1,2*n*v.GRID)):
                        if not curv(side,t):near=False;break
                    v.ERR=errors[j]
                    if near:return True
                c=(l+u)//2
                z=I(c,c)
                if not touch and q(z,0).l>0:
                    dist=I(0,u-c)
                    if (q(z,0)+q(z,1)*v.span(u-c)+q(a,2)*dist*dist/2).l>0:return True
                return False
            if not good(lo,hi):bad.append((side,j))
    if not bad:return (1,len(todo),depth)
    if depth>=16:raise ArithmeticError('unresolved',box,ok,bad[:5])
    i=0 if d.h-d.l>r.h-r.l else 2
    mid=(box[i]+box[i+1])//2
    a=proof(box[:i+1]+(mid,)+box[i+2:],bad,depth+1)
    z=proof(box[:i]+(mid,)+box[i+1:],bad,depth+1)
    return (a[0]+z[0],a[1]+z[1]+len(todo)-len(bad),max(a[2],z[2]))
# Check the assumptions used by the contact cover. Every grid endpoint
# belongs to a closed test cell. Every intersection inherited in the
# recursion is also covered on each child box.
for j,(lo,hi,mid,_) in enumerate(steps):
    assert lo==j*B//(2*v.GRID) and hi==(j+1)*B//(2*v.GRID)
    assert mid.l==mid.h==(2*(j//2)+1)*B//(2*v.GRID)
print('d in [0.98,1], R in [1.11,1.15], variance 0.02',flush=True)
stats=proof((98*B//100,B,111*B//100,115*B//100),[(s,j) for s in (0,1) for j in range(len(steps))])
print('Parameter leaves, certified sign boxes, maximum depth:',*stats)
print("PASS. Compact signs for both weighted slacks, all parameter boxes.")
