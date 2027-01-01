"""Signed contact test for PC-6135. See window.md.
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
spec=util.spec_from_file_location("pinned_contact",file)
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
def item(l,r,a,b):
    q=v.power_sums(I(l))[2]/6
    Q=v.power_sums(I(r))[2]/6
    k=(b-r)/l/q
    h=1/Q
    assert 0<h.l<=h.h<=B and -3*B<k.l<k.h<0
    y=[h+k+a,-r*h-l*k+b]
    for n in v.nodes[1:10]:
        x=h*v.exp(v.tau*n-r*(n-1))
        z=k*v.exp(v.tau*n-l*(n-1))
        y.extend([x+z,-r*x-l*z])
    return y,h,k
def vertex(a,b):
    x,h,k=item(4,8,a,b)
    if not v.norm_ok((None,x[0],x[1],None,x),H):
        raise ArithmeticError("head bounds",x[:2])
    def real(s,j,zone):
        y=s-1
        A=v.sig-8
        D=v.sig-4
        val=h*v.enclose_exp(A*y+v.sig)*v.power(A,j)+k*v.enclose_exp(D*y+v.sig)*v.power(D,j)
        if zone==3:return val
        f,d,e=[(a+b*y-3*y*y,b-6*y,I(-6)),(a-y/2,I(-1)/2,I(0)),(-I(3)/20,I(0),I(0))][zone]
        return val+v.enclose_exp(v.sig*s)*[f,d+v.sig*f,e+2*v.sig*d+v.sig*v.sig*f][j]
    def lower(l,u,depth):
        nonlocal count
        s=I(l,u)
        def value(t,j):
            w=v.pv(m,t-mid,j)
            return w if side else real(t,j,zone)-w
        j=2 if touch else 1 if side and l==0 else 0
        ok=value(s,j).l>0
        if not ok and j==0:
            c=(l+u)//2
            dist=I(0,u-c)
            z=I(c,c)
            vmin=value(z,0)+value(z,1)*v.span(u-c)+value(s,2)*(dist*dist/2)
            ok=vmin.l>0
        if ok:
            count+=1
            return
        if depth>=25:
            raise ArithmeticError("rejected box",side,l/B,u/B,j,zone,value(s,j))
        c=(l+u)//2
        lower(l,c,depth+1)
        lower(c,u,depth+1)
    leaves=[]
    for side in [0,1]:
        count=0
        for idx in range(46*v.GRID):
            lo,hi,mid,touch=v.loc(idx)
            assert lo==idx*B//(2*v.GRID) and hi==(idx+1)*B//(2*v.GRID)
            zone=0 if lo<19*B//16 else 1 if lo<11*B//8 else 2 if lo<7*B//4 else 3
            v.ERR=v.error_constants(idx)
            m=v.project(tab[idx//2][side],x)
            lower(lo,hi,0)
        leaves.append(count)
    print("vertex",a,b,"accepted cells in physical and Fourier variables",*leaves,flush=True)
for i in [-3,3]:
    for j in [-1,1]:
        vertex(I(i)/20,I(j)/2)
print("PASS: four vertices on [0,23], plus the analytic continuation in the proof")
