from itertools import permutations,product,combinations
from collections import Counter
from math import prod
def det(M):
 return sum((-1)**sum(i<j and p[i]>p[j] for i in p for j in p)*prod(M[i][p[i]]for i in p) for p in permutations(range(len(M))))
def gram(a,n):
 M=[[6]*n for _ in range(n)]
 for v,(i,j) in zip(a,combinations(range(n),2)):M[i][j]=M[j][i]=v
 return M
def good(a,n):
 M=gram(a,n)
 return all(det([[M[i][j]for j in I]for i in I])>=0 for I in combinations(range(n),3)) and all(det([[M[i][j]for j in I]for i in I])==0 for I in combinations(range(n),4))
if __name__=='__main__':
 for n in [4,5]:
  V=[a for a in product([3,-2,-5],repeat=n*(n-1)//2) if good(a,n)]
  print(n,len(V),Counter(tuple(sorted(a)) for a in V))
  print(V[:22])
