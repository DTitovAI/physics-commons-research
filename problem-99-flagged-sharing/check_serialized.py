"""Read the two rational Choi matrices back and test the live-event inequalities."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path


def entry(channel,i,a,j,b,d):
    row,col=sorted((i*d+a,j*d+b),reverse=True)
    return Fraction(channel["lower"][row][col],channel["scale"])


def two_step_effect(first,second,d):
    live=range(d-1)
    later=[[sum(entry(second,a,t,b,t,d) for t in live) for b in live] for a in live]
    return [[sum(entry(first,j,a,i,b,d)*later[a][b] for a,b in product(live,repeat=2))
             for j in live] for i in live]


def has_positive_ldl(matrix):
    # LDL without permutation. Earlier pivots are strictly positive when a
    # negative pivot supplies the explicit negative leading principal minor.
    a=[row[:] for row in matrix]
    n=len(a)
    for k in range(n):
        pivot=a[k][k]
        if pivot<0:
            return False
        assert pivot>0, "singular leading pivot"
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j]-=a[i][k]*a[k][j]/pivot
    return True


def check():
    pair=json.loads(Path("submission/certificate.json").read_text())
    d=pair["dimension"]
    results={}
    for label,first,second,limit,budget in (
        ("forward",pair["first"],pair["second"],38,1),
        ("reverse",pair["second"],pair["first"],3,1),
        ("forward_with_nine_live",pair["first"],pair["second"],349,9)):
        e=two_step_effect(first,second,d)
        assert all(e[i][j]==e[j][i] for i,j in product(range(d-1),repeat=2))
        margins=[has_positive_ldl([[budget*int(i==j)-k*e[i][j] for j in range(d-1)]
                                  for i in range(d-1)]) for k in (limit,limit+1)]
        assert margins==[True,False]
        results[label]={"last_positive":limit, "first_negative":limit+1}
    return results


if __name__ == "__main__":
    print(json.dumps(check(),indent=2))
