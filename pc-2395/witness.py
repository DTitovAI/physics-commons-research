"""Forward enclosure of both blocks. All polynomial sign tests are rational."""
from fractions import Fraction as F
if not __debug__:
    raise SystemExit("Run without -O")
a=F('.97827286')
b=1-a
D=F('3375.023356')
k=F('.389441755')
def test(name,d,p,q,ex,K,targets):
    d,ex,K=F(d),F(ex),F(K)
    tr=D+d+ex*(p+q)
    det=D*d+ex*(p*d+q*D)
    w=p*D+q*d+ex*(p+q)**2
    def transverse(x):
        return x*x-tr*x+det
    def longitudinal(x):
        y=x*x
        return y*y-(tr*tr-2*det)*y+det*det+2*K*(det*(p*d+q*D)-y*w)
    t,l,u,v=map(F,targets.split())
    h=F('.00001')
    assert 0<t-h<t+h<l-h<l+h<u-h<u+h<v-h
    for fn,root,sgn in [(transverse,t,1),(transverse,u,-1),
                        (longitudinal,l,1),(longitudinal,v,-1)]:
        assert sgn*fn(root-h)>0 and sgn*fn(root+h)<0
    print(name,targets,"within",float(h),"meV each")
test("in-plane","3381.087239",a,F(1),k,"6.162393639",
     "3375.38 3377.35 3381.501017 3391.70")
test("axial","3420.537761",b,a,2*k,"11.208304728",
     "3375.04 3375.23 3421.30 3432.30")
def residue(t,u,l,v):
    t,u,l,v=map(F,(t,u,l,v))
    return (l*l-t*t)*(v*v-t*t)/(2*t*(u*u-t*t))
x=residue('3375.38','3381.50','3377.35','3391.70')
z=residue('3375.04','3421.30','3375.23','3432.30')
R=z/x
print("nominal two-pole reduced residues",float(x),float(z))
print("ratio and powers",*[float(R**j) for j in (1,2,4)])
assert F('.0447')<R<F('.0448')
