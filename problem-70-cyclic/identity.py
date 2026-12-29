"""Expand the two squared inequalities as integer coefficient arrays.
Convolution in (u,w), rows in ascending u and columns in ascending w.
"""
from collections import defaultdict
def mul(A,B):
    C=defaultdict(int)
    for (i,j),a in A.items():
        for (k,l),b in B.items(): C[i+k,j+l]+=a*b
    return C
def diff(A,*others):
    C=defaultdict(int,A)
    for B in others:
        for key,b in B.items(): C[key]-=b
    return C
def show(C):
    for i in range(max(k[0] for k in C)+1):
        print(*(C[i,j] for j in range(max(k[1] for k in C)+1)))
    assert min(C.values())>=0 and C[0,2]>0 and C[2,0]>0
if __name__=='__main__':
    H={(1,0):1,(1,1):1,(0,1):18}
    J={(0,0):5,(0,1):9}
    D=mul(H,J)
    A=mul({(2,1):18,(1,1):36},J)
    B=mul({(1,0):16,(0,0):80},H)
    C=diff(mul({(2,0):1,(1,0):10,(0,0):25},D),A,B)
    E=diff(mul(C,C),mul({(0,0):4},mul(A,B)))
    show(C)
    show(E)
    print('Integer polynomial coefficients PASS')
