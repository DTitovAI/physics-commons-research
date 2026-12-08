"""Optional floating check using normalized Fock states, NumPy and finite differences.
Stand-alone: no imports from the interval computation. No role in the sign proof.
"""
import math
import numpy as np

# The list has a different ordering from the monomial certificate.
states=[(a,b) for b in range(3) for a in range(3-b)]
def annihilator(j):
    A=np.zeros((6,6))
    for k,ab in enumerate(states):
        n=ab[j]
        if n:
            c=list(ab)
            c[j]-=1
            A[states.index(tuple(c)),k]=math.sqrt(n)
    return A
a=annihilator(0)
b=annihilator(1)
H=1j*(b.T@a-a.T@b)
w,O=np.linalg.eigh(H)
n_b=np.diag(b.T@b)
E=np.diag([1 if i+j==2 else 7/11 if i else 4/5 for i,j in states])
G=a.T@np.diag([6/11 if i else 3/5 for i,j in states])
assert np.allclose(E.T@E+G.T@G,np.eye(6))
# Ancillas: each output is split directly among return, observed, and unobserved modes.
def instrument(t,phi,eta):
    U=((O*np.exp(-2j*math.atan(t)*w))@O.conj().T)*np.exp(1j*phi*n_b[:,None])
    isom=np.zeros((2,3,3,6,6),complex)
    for k,(A,B) in enumerate(states):
        for y in range(B+1):
            for l in range(B-y+1):
                h=B-y-l
                pref=math.sqrt(math.comb(B,y)*math.comb(B-y,l))
                coeff=pref*.6**h*(.8*math.sqrt(eta))**y*(.8*math.sqrt(1-eta))**l
                isom[:,l,y,states.index((A,h)),k]=coeff
    V=np.array([isom[i]@U@K for i,K in enumerate([E,G])])
    C=V.reshape(-1,6)
    assert np.linalg.norm(C.conj().T@C-np.eye(6))<1.e-13
    return V
def density(t,phi,eta,probe):
    # probe rows for a photon initially in A or B. The columns are an idle reference.
    V=instrument(t,phi,eta)
    X=V[:,:,:,:,[states.index((1,0)),states.index((0,1))]]@probe
    W=np.einsum('qkbfd,pladr->abrlkpqf',V,X,optimize=True)
    C=W.reshape(9*probe.shape[1],-1)
    rho=C@C.conj().T
    assert abs(rho.trace()-1)<1e-12
    return rho
def qfi(t,eta,P):
    rho=lambda phi:density(t,phi,eta,P)
    e,U=np.linalg.eigh(rho(0.))
    h=2.e-5
    grad=(rho(-2*h)-8*rho(-h)+8*rho(h)-rho(2*h))/(12*h)
    Z=U.conj().T@grad@U
    d=e[:,None]+e[None,:]
    mask=d>1e-14
    return 2*np.sum(abs(Z[mask])**2/d[mask])
roots=[.005377961430849,.036656042640842,.137315823857189,.141729040337959,
       .57117951969915,.571472724191708]
expected=np.array([[.000024009644,.511815475368],[.001114271636,.510669066679],
    [.015395537821,.486629134267],[.016381138662,.484317753676],
    [.117360390579,.041945558482],[.117314206862,.041810759704],
    [.121517969090,.070800893805],[.000003320617,.511836356054]])
basis=[np.asarray([[1.],[0.]]),np.asarray([[0.],[1.]])]
for t,pair in zip(roots+[.52,.002],expected):
    assert all(abs(qfi(t,1,P)-v)<1.e-9 for P,v in zip(basis,pair))
print('16 unit-collection QFIs agree within 1e-9.')
tests=basis+[np.array([[.005],[math.sqrt(1-.005**2)]]),np.array([[1.],[1j]])/math.sqrt(2),
             np.eye(2)/math.sqrt(2),np.array([[1,1j],[2-1j,3]])/4]
count=0
for eta in [.03,.39,.85,1.]:
    assert qfi(.002,eta,basis[1])/eta>.511835
    for t,bound in zip(roots,[.511826,.5112,.498,.497,.25,.25]):
        for P in tests:
            assert qfi(t,eta,P)/eta<bound
            count+=1
print(count,'sampled input-efficiency tests under the stated EP bounds.')
