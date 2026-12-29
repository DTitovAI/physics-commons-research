"""Check all rounding estimates for the uniform rank-four tube."""
from fractions import Fraction as F
eps=F(1,4000000)
k=F(17,5000)
b=F(3,1000)
tlo,thi=F(128,100),F(1281,1000)
qlo,qhi=F(561,1000),F(562,1000)
assert tlo**2-1-tlo/2<0<thi**2-1-thi/2
assert qlo < tlo/(1+tlo) and thi/(1+thi)<qhi
assert 3*eps<(2+tlo)/4*F(1,1000)**2
assert 3*eps<(1+tlo)*F(1,1000)**2
slo,rlo,rhi=F(999,1000),F(559,1000),F(563,1000)
assert rlo < qlo*(1+slo)/2-F(1,1000)
assert qhi+F(1,1000)<=rhi
assert rlo*(slo-rhi)>F(6,25)
assert 6*F(4,3)*eps/F(6,25)<(b-eps)**2
assert eps < 1-3*thi/4
assert b<k-eps
assert 3*(1+thi+eps-b)<7*(1-eps-b)
print("uniform PPT tube, Frobenius radius",eps,"in I+tP normalization PASS")
