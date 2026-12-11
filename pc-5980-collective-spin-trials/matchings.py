"""Average all perfect-matching singlets and compare with the spin-zero projector."""
from itertools import product
from math import comb, factorial
import json


def matchings(sites):
    if not sites:
        yield ()
        return
    i=sites[0]
    for p in range(1,len(sites)):
        for rest in matchings(sites[1:p]+sites[p+1:]):
            yield ((i,sites[p]),)+rest


def amplitudes(matching):
    terms={0:1}
    for a,b in matching:
        terms={bits|(1<<site):sign*value
               for bits,value in terms.items() for site,sign in ((a,1),(b,-1))}
    return terms


def check():
    records={}
    for n in (2,4,6,8):
        m=n//2
        zero_z=[x for x in range(1<<n) if bin(x).count("1")==m]
        row={x:i for i,x in enumerate(zero_z)}
        d=len(row)
        gram=[[0]*d for _ in range(d)]
        count=0
        for pairs in matchings(tuple(range(n))):
            count+=1
            z=amplitudes(pairs)
            for x,a in z.items():
                for y,b in z.items():
                    gram[row[x]][row[y]]+=a*b
        assert count==factorial(n)//((1<<m)*factorial(m))
        catalan=comb(n,m)//(m+1)
        scale=count*(1<<m)
        assert sum(gram[i][i] for i in range(d))==scale
        # G is 2^m times the sum of normalized projectors. Tr, G^2 and
        # J_+G=0 identify its range with the entire spin-zero sector.
        for i,j in product(range(d),repeat=2):
            assert catalan*sum(gram[i][k]*gram[k][j] for k in range(d))==scale*gram[i][j]
        raised=[x for x in range(1<<n) if bin(x).count("1")==m-1]
        for x in raised:
            preimages=[row[x|(1<<bit)] for bit in range(n) if not x&(1<<bit)]
            assert all(sum(gram[k][j] for k in preimages)==0 for j in range(d))
        records[str(n)]={"matchings":count,"singlet_dimension":catalan,"numerator":1}
    return records


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
