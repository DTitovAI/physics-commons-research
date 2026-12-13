"""Generate a modified verifier from the SHA-256 pinned source of Z. Zhang, #737.
No network calls or code execution. Use Python 3.10+.
"""
from hashlib import sha256
from pathlib import Path
import sys

src = Path(sys.argv[1]).read_bytes()
if sha256(src).hexdigest() != '5f9a11ed0c65b4b70831da30fcd15fd51318ee39042396710a6790ddf47dd37f':
    raise ValueError('need the exact moments.cpp from #737, byte for byte')
s = src.decode()

def change(a,b):
    global s
    if s.count(a) != 1:
        raise RuntimeError(a)
    s=s.replace(a,b)

s = """// SPDX-License-Identifier: Apache-2.0
// Adapted from Zongzheng Zhang's study/moments.cpp, #737
// https://github.com/ZZongzheng0918/physics-commons-pc-90029/tree/c16c5064b58d8292465571b99ffcbdc8b682cccd
// Changes by Denis Titov: add the signed quadratic enclosure and support
// test, change threshold, search logic, error guards, usage and output.
""" + s
change('#include <stdio.h>', '#include <stdio.h>\n#include <initializer_list>\n#include <cfenv>')
change('double curvature,','double P,W,curvature,')
change('{flow,-t2,curv.u','{flow,-t2,P.u,T2.u,curv.u')
change('static int used;',Path(__file__).with_name('second.hpp').read_text()+'\nstatic int used;')
change('static long long count[4]', 'static long long count[5]')
change('double score=test(a,k,da,dk);','''double score;
 if(level>=5 && a>.275 && a<.385 && k>.47 && k<.76){
    score=signed_test(a,k,da,dk,0,cutcells);
    if(!(score>0) && level>=7 && score>-.022) score=signed_test(a,k,da,dk,cutcells/16,cutcells);
    if(!(score>0) && level>=9) score=signed_test(a,k,da,dk,cutcells/32,cutcells);
    if(!(score>0) && (level>=7 || a>.35 || k>.70)) score=testAt(a,k,da,dk,32);
    else used=4;
 }else score=test(a,k,da,dk);''')
s=s.replace('count[2]+count[3]','count[2]+count[3]+count[4]')
change('polynomial=%lld attempts','polynomial=%lld quadratic=%lld attempts')
change('count[2],count[3],attempts','count[2],count[3],count[4],attempts')
s=s[:s.index(' if(argc<3)')]+r'''
 if(fegetround()!=FE_TONEAREST || DBL_MAX_EXP!=1024 || DBL_MIN_EXP!=-1021)abort();
 if(argc!=4)return 2;
 const int s=atoi(argv[1]),lev=atoi(argv[2]),start=atoi(argv[3]),stop=start+1,limit=10;
 if(lev<1 || lev>3 || s<7400 || s>7600 || start<1 || start>12)return 2;
 target=I(s)/100000;mesh(lev);polynomials();
 printf("sigma=%d/100000 h_level=%d steps=%d blocks=[%d,%d) limit=%d\n",s,lev,ncell,start,stop,limit);
''' + s[s.index(' for(int b=start;b<stop;b++){'):]
# Optional wider rounding guards. Both versions use strict binary64.
if len(sys.argv)>2:
    if sys.argv[2:]!=['wide'] or s.count('0x1p-50')!=2:
        raise ValueError('optional flag: wide')
    s=s.replace('0x1p-50','0x1p-49')
Path('verify.cpp').write_bytes(s.encode())
print(sha256(s.encode()).hexdigest())
