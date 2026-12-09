"""Verify the low-charge extension for the comparison of three and four electrons."""
import json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import defaultdict

from moments import add,clean,embedded_entry,mean_angular
from channels import partition
from pair_floor import excitation,floor,pair_tests,sectors
from rydberg import one_shell,single_gap,HARMONICS
from helium import trial_lower,terms
from lithium_trial import general_trial
from verify import SCALE,blocks,mat_square,positive,rounded


def refine(maxn):
    result=[]
    harmonics=[h for level in HARMONICS for h in level]
    for i,h in enumerate(harmonics):
        assert mean_angular(h,h)>0
        for j in range(i):
            assert mean_angular(h,harmonics[j])==0
    for dets,a,_ in blocks(4):
        size=len(dets)
        a2=mat_square(a)
        parts=defaultdict(lambda:[[F(0)]*size for _ in dets])
        for i,j in combinations_with_replacement(range(size),2):
            bra,ket=dets[i],dets[j]
            groups={k:dict(v) for k,v in partition(bra,ket).items()}
            _,sq=embedded_entry(bra,ket)
            total=dict(sq)
            add(total,{1:-a2[i][j]})
            for v in groups.values():
                add(total,v,-1)
            assert not clean(total)
            for k in range(3,maxn+1):
                for h,c in one_shell(k,bra,ket).items():
                    add(groups.setdefault((h,1),{}),{1:-c})
                    mat=parts[h,1,single_gap(k,h)]
                    mat[i][j]=mat[j][i]=rounded({1:c})
            for (h,x),entry in groups.items():
                e=single_gap(maxn+1,h) if x==1 else excitation(h,x)
                mat=parts[h,x,e]
                mat[i][j]=mat[j][i]=rounded(entry)
        result.append((a,dict(parts)))
    return result


def lower(z,s,weights,rows):
    c=floor(4,0,0,weights)
    assert s>c
    assert all(z*excitation(h,x)+floor(4,h,x,weights)>s for h,x in sectors(4))
    for a,parts in rows:
        dim=len(a)
        b=[[v-(c if i==j else 0) for j,v in enumerate(row)] for i,row in enumerate(a)]
        positive(b)
        test=mat_square(b)
        for i,j in combinations_with_replacement(range(dim),2):
            test[i][j]-=(s-c)*b[i][j]
        for (h,x,e),r in parts.items():
            w=(s-c)/(z*e+floor(4,h,x,weights)-s)
            for i,j in combinations_with_replacement(range(dim),2):
                test[i][j]-=w*(r[i][j]+(F(dim,SCALE) if i==j else 0))
        positive(test)


def main():
    data=json.loads(Path(__file__).with_name("low.json").read_text())
    rows=refine(data["max_shell"])
    basis=terms(data["he_degree"])
    assert set(map(int,data["cases"]))==set(range(14,21))
    for key,case in data["cases"].items():
        z=int(key)
        weights=tuple(map(F,case["weights"]))
        for mat in pair_tests(weights):
            positive(mat)
        s4=F(case["s4"],data["s4_den"])
        lower(z,s4,weights,rows)
        p={k:F(c,data["he_den"]) for k,c in zip(basis,case["helium"])}
        s2=trial_lower(z,p)
        t=case["trial"]
        val={(F(t["b"]),j):F(z)**j*c for j,c in enumerate(t["coefficients"])}
        e3=general_trial(z,F(t["a"]),val)
        d=-F(9,4)*z*z+z*(s2+s4)-2*e3
        assert d>0
        print(f"N=3  Z={z}  D_3 > {int(d*10**6)}/10^6 hartree")


if __name__=="__main__":
    main()
