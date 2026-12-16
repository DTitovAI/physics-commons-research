"""Direct matrix and failure tests on a small block. Requires NumPy."""
import numpy as np
from check import steane, span, errors, parity

rows, (table, _) = steane()
I = np.eye(128, dtype=complex)

def paul(e):
    # X^x Z^z. A constant phase on any one jump is immaterial.
    x, z = e & 127, e >> 7
    return I[:, np.arange(128)^x] * np.array([(-1)**parity(z & t) for t in range(128)])

D0 = span(rows)
code = np.zeros((128,2),complex)
code[D0,0] = 1/np.sqrt(8.)
code[[v^127 for v in D0],1] = 1/np.sqrt(8.)
V = np.hstack([paul(table[s][1])@code for s in range(64)])
assert np.linalg.norm(V.conj().T@V-I)<1e-12
weights = np.repeat([table[s][0] for s in range(64)],2)
W = np.diag(np.exp(weights))
def diss(L,O):
    A = L.conj().T@L
    return L.conj().T@O@L - (A@O+O@A)/2

cooling = np.zeros_like(I)
for f in errors(7,1):
    i = ((f & 127) | (f>>7)).bit_length()-1
    active = np.repeat([(table[s][1] & (129<<i)) == f for s in range(64)],2)
    jump = (V.conj().T@paul(f)@V)*active
    cooling += diss(jump,W)
assert np.linalg.norm(cooling-(np.exp(-1)-1)*weights*W)<1e-11

X,Z = paul(1),paul(128)
B = V.conj().T@(X+0.3j*Z)@V
K = B+B.conj().T
Sinv = np.diag(np.exp(-weights/2))
bound = 2*(3*np.exp(.5))**2
actual = Sinv@(1j*(K@W-W@K)+diss(B,W))@Sinv
assert np.linalg.norm(actual,2)<=bound*(np.linalg.norm(K,2)+np.linalg.norm(B,2)**2)
print("direct cooling identity and coherent noise estimate passed")
# Single errors preserve all logical observables on input to the code.
for P in (X,Z,X@Z):
    C = V.conj().T@P@V
    for op in ([[1,0],[0,-1]],[[0,1],[1,0]]):
        O = np.kron(np.eye(64),op)
        assert np.linalg.norm((C@O-O@C)[:,:2])<1e-12
        assert np.linalg.norm(diss(C,O)[:,:2])<1e-12
# Bare transversal Z product changes the logical phase under an X error.
assert np.linalg.norm((paul(127<<7)@X+X@paul(127<<7))@code)<1e-12
assert np.linalg.norm((paul(127<<7)@X-X@paul(127<<7))@code)>1
# An unprotected logical rotation leaves every check silent.
plus = np.ones(2)/np.sqrt(2)
Y = np.array([[0,-1j],[1j,0]])
rotated = (np.eye(2)-1j*Y)@plus/np.sqrt(2)
assert abs(abs(rotated[1])**2-1)<1e-12
print("bare sign error detected, collective logical drift changes TV by 1/2")

# Resolve a group into separate channels with syndrome-dependent phases.
f = 1
U = V.conj().T@paul(f)@V
active = np.repeat([(table[s][1] & 129)==f for s in range(64)],2)
phases = np.exp(1j*np.repeat(np.arange(64),2))
Js = [(U*active)/np.sqrt(2), (U*(active*phases))/np.sqrt(2)]
assert np.linalg.norm(sum(diss(j,W) for j in Js)-diss(U*active,W))<1e-11
assert np.linalg.norm(np.vstack(Js),2)<=1+1e-12
print("grouped phase-split cooling passed")
