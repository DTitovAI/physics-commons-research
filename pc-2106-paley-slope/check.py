"""Integer tests. Counts by weight from Zurel, Jana and de Silva,
arXiv:2603.18560, Appendix C, Table 5. No other files required.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod

WEIGHTS = {5: {0: 1, 4: 40, 5: 40},
 11: {0: 1, 6: 528, 8: 7920, 9: 11000, 10: 23760, 11: 15840},
 17: {0: 1,
      8: 2720,
      10: 77248,
      11: 220864,
      12: 1214752,
      13: 3179680,
      14: 7936960,
      15: 12206272,
      16: 12404152,
      17: 5804072},
 23: {0: 1,
      9: 10120,
      12: 366528,
      13: 2003760,
      14: 13115520,
      15: 62298720,
      16: 241544160,
      17: 803325600,
      18: 2154216064,
      19: 4512831840,
      20: 7226651520,
      21: 8268193824,
      22: 6005888064,
      23: 2090613888},
 29: {0: 1,
      12: 43848,
      13: 82824,
      14: 1714944,
      15: 13739040,
      16: 90658176,
      17: 571797408,
      18: 3028883424,
      19: 13993514304,
      20: 56123954040,
      21: 192285362808,
      22: 559241011200,
      23: 1362023628000,
      24: 2723779515240,
      25: 4357956668520,
      26: 5363900914848,
      27: 4767732820928,
      28: 2724475922400,
      29: 751572223008},
 41: {0: 1,
      14: 13120,
      16: 298480,
      17: 984000,
      18: 51010560,
      19: 241860640,
      20: 3178539760,
      21: 21320311600,
      22: 169521814400,
      23: 1076372094720,
      24: 6584910839040,
      25: 35468786005600,
      26: 175512737265408,
      27: 778023868378880,
      28: 3116202323611840,
      29: 11168036013571840,
      30: 35749106898555904,
      31: 101465555251461632,
      32: 253683676686494280,
      33: 553469380198545480,
      34: 1041846451913296000,
      35: 1666936669433112672,
      36: 2222593774949021136,
      37: 2402798170045927120,
      38: 2023411266902614720,
      39: 1245175538958225280,
      40: 498070323942465632,
      41: 97184444550609056},
 47: {0: 1,
      15: 1141536,
      18: 50417840,
      20: 55935264,
      21: 2167776864,
      22: 12302333472,
      23: 115066828800,
      24: 957374289216,
      25: 7020700962528,
      26: 47575787881248,
      27: 296009366479904,
      28: 1691060003624640,
      29: 8862795495027936,
      30: 42539887522934208,
      31: 186634650694261440,
      32: 746558999374719168,
      33: 2714712409349744760,
      34: 8942498372112933936,
      35: 26572195657617214176,
      36: 70859323050286695456,
      37: 168529756696023632448,
      38: 354799566202158364320,
      39: 655015292493578207136,
      40: 1048023930654922368576,
      41: 1431446993858724464160,
      42: 1635940023559588443840,
      43: 1521804500115282894720,
      44: 1106766736976396745216,
      45: 590275754871576999040,
      46: 205313252389258020096,
      47: 34946943259659753984}}


def weight_slope(p):
    counts=WEIGHTS[p]
    assert sum(counts.values())==3**(p-1)
    terms={w:a*Q(-1,2)**w for w,a in counts.items()}
    W=sum(terms.values())
    assert W>0 and (W.numerator-W.denominator)%p==0
    slope=p-Q(3,2)*sum(w*a for w,a in terms.items())/W
    return slope,W/3**(p-1)

def chi(x,p):
    z=pow(x,(p-1)//2,p)
    return -1 if z==p-1 else z

def spin(p,full):
    # Build the exponent incrementally. The extra index p is infinity.
    indices=range(p+1) if full else range(1,p)
    mat=[[1 if j==p else chi(j-k,p) for k in indices if k<j] for j in indices]
    vals=[0,0,0]
    def rec(s,e,sign):
        if len(s)==len(mat):
            vals[e%3]+=sign
            return
        diff=sum(x*y for x,y in zip(s,mat[len(s)]))
        rec(s+[1],e+diff,sign)
        rec(s+[-1],e-diff,-sign)
    # Pair each configuration with its global reversal.
    rec([1],0,2)
    return vals[0]-vals[2],vals[1]-vals[2]

def orbit(p,ell):
    h=(p-1)//4
    assert h==ell and ell in (7,13)
    g=next(g for g in range(2,p) if len({pow(g,i,p) for i in range(p-1)})==p-1)
    blocks=[[pow(g,i+4*j,p) for j in range(h)] for i in range(4)]
    c=sum(chi(1-y,p) for y in blocks[2])
    u=sum(chi(1-y,p) for y in blocks[1])
    assert h*u%3
    vals=[0,0,0]
    for s in product((1,-1),repeat=4):
        x={v:r for r,block in zip(s,blocks) for v in block}
        e=sum(chi(i-j,p)*x[i]*x[j] for i in x for j in x if i<j)
        e4=h*(u*(s[0]-s[2])*(s[1]-s[3])+c*(s[0]*s[2]-s[1]*s[3]))
        assert (e-e4)%3==0
        vals[e%3]+=prod(x.values())
    assert vals[1]==vals[2]
    total=vals[0]-vals[2]
    assert total==(6 if c%3 else -6) and total%ell
    print("p",p,"fixed-configuration sum",total,"T mod",ell,"=",total%ell)

if __name__=="__main__":
    expected={5:Q(5,2),11:0,17:Q(17,722),23:0,29:Q(29,2),41:Q(6929,1510322),47:0}
    for p in expected:
        slope,success=weight_slope(p)
        assert slope==expected[p]
        print("p",p,"weight slope",slope,"positive threshold",slope<1)
        if p in (5,17):
            b,j=spin(p,True)
            T,j0=spin(p,False)
            assert j==2*b and b and j0==0
            assert Q(9*b*b,6**(p+1))==success
            assert 2*p*Q(T,b)**2==slope
            print("  full spin sum coefficient",b,"two-site sum",T,"both identities match")
    orbit(29,7)
    orbit(53,13)
