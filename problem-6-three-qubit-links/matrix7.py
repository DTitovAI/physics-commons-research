"""Seven physical qubits, direct success probabilities and logical purities."""
from pathlib import Path
from functools import reduce
import numpy as np
if not __debug__:raise RuntimeError('enable assertions')
I=np.eye(2);X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);Y=1j*X@Z
def P(i):
 return reduce(np.kron,([I,X,Z,Y][((i>>j)&1)+2*((i>>(j+7))&1)] for j in range(6,-1,-1)))
R=reduce(np.kron,[(np.sqrt(7)*I+X+Y+Z)/2]*7)
J=np.eye(128)
# Canonical kernel family as used in the representative calculation.
g=[13396,6250,10785,15744]
H=np.loadtxt('seven.dat').reshape(128,16,64,2) @ np.array([1,7**.5])
err=0;n=0
for orient in [0,1,45,127]:
 def flip(i):
  z=(i^(i>>7))&orient
  return i^z^(z<<7)
 T=[P(flip(i))for i in g]
 for s in range(16):
  proj=J
  for j,m in enumerate(T):proj=(proj@(J+(-1)**(s>>j&1)*m))/2
  assert np.trace(proj)==8 and np.array_equal(proj@proj,proj)
  A=16*(proj@R@proj)
  q=H[orient,s]
  err=max(err,abs(np.trace(A)/q[0]-1),abs(8*np.vdot(A,A)/(q@q)-1))
  n+=1
assert err<1.e-11
print('direct seven-qubit trace and purity tests',n,'maximum relative error',format(err,'.3g'))

