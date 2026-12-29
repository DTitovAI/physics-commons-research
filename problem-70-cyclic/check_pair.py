"""Exact integer check. The printed units scale f_i by sqrt(2)."""
from itertools import product
H=lambda i,j,a,b:(1 if i==j else -1)*(7*(a==j)-1)*(7*(b==i)-1)
f=[[(i,a) for i,a in product(range(3),repeat=2) if len({i,a,k})==3] for k in range(3)]
M=[[sum(H(i,j,a,b) for i,a in u for j,b in v) for v in f] for u in f]
print('twice the compression',M)
assert M==[[-70,12,12],[12,-70,12],[12,12,-70]]
assert sum(H(i,i,a,a) for i,a in product(range(3),repeat=2))==114
assert sum(H(*args) for args in product(range(3),repeat=4))==-48
assert 2*41**2>57**2 and 9>2*2**2
assert 3*sum(M[i][i] for i in range(3))-sum(map(sum,M))==-82*6
# Fourier transformation in Z[omega]. With an input z_i+z_j-2 delta_ij z_i,
# unnormalised coefficients are 3,3,-6.
for k in (1,2):
    for a,b in product(range(3),repeat=2):
        counts=[0]*3
        for i,j in product(range(3),repeat=2):
            counts[(k*i-a*i-b*j)%3]+=1-2*(i==j)
            counts[(k*j-a*i-b*j)%3]+=1
        assert counts[1]==counts[2] and counts[0]-counts[1]==3*((a==0)+(b==0)-2*(a==b))*((a+b)%3==k)
# All phases via exponents mod four. Products are scaled by sqrt(6).
extra=[0]*9
for k in (1,2):
    pi=[(k-i)%3 for i in range(3)]
    c=[-2 if i==pi[i] else 1 for i in range(3)]
    for i,j,u,v in product(range(3),repeat=4):
        keep=all(((i==r)-(j==r)-(u==r)+(v==r))%4==0 for r in range(3))
        assert keep==((i==j and u==v) or (i==u and j==v))
        if i==u and j==v and i!=j:extra[3*i+pi[j]]+=abs(c[i]*c[j])
assert max(extra)<=4
print('Tr H = 114, Tr HP = -82, product test = -48. Extra diagonal in sixths:',extra)
