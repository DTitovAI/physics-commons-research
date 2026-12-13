"""Cross-check reports and regenerate source digests. Does not replace a sweep."""
from pathlib import Path
import hashlib,json,re,subprocess,sys,tempfile
def check(ok):
    if not ok: raise ValueError('inconsistent input or record')
root=Path(__file__).resolve().parent
original=Path(sys.argv[1]).resolve()
for level in (1,2):
    r=json.loads((root/f'level{level}.json').read_bytes())
    check(r['level']==level)
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable,'-IB',str(root/'build.py'),str(original)]+(['wide'] if level==2 else []),check=True,cwd=tmp,stdout=subprocess.PIPE)
        check(hashlib.sha256((Path(tmp)/'verify.cpp').read_bytes()).hexdigest()==r['sha256'])
    leaves=quad=depth=0
    check(len(r['results'])==12)
    for j,z in enumerate(r['results'],1):
        check(j==z['block'])
        a,b,c=z['lines']
        check(a==f'sigma=7448/100000 h_level={level} steps={336*(2**level)} blocks=[{j},{j+1}) limit=10')
        m=re.fullmatch(r'block (\d+) passed, cumulative leaves (\d+), depth (\d+), minimum (\S+)',b)
        check(m and int(m[1])==j and int(m[2])==z['leaves'] and 0<float(m[4])<1e10)
        depth=max(depth,int(m[3]))
        check(c.startswith(f'VERIFIED blocks=[{j},{j+1}) '))
        t=dict(re.findall(r'(\w+)=(\S+)',c))
        n=sum(int(t[k]) for k in ('direct','dual','rotated','polynomial','quadratic'))
        check(n==z['leaves']==int(t['leaves']) and n>=32 and (n-32)%3==0)
        check(0<float(t['minimum'])<1e10 and int(t['quadratic'])==z['quadratic'])
        leaves+=n
        quad+=z['quadratic']
    check(r['totals']==dict(leaves=leaves,quadratic=quad))
    check((leaves,quad,depth)==((65343,53363,7) if level==1 else (59097,47966,7)))
    print('level',level,'source verified, 12 blocks, leaves',leaves,'signed',quad,'depth',depth)
print('Stored reports consistent. Run sweep.py to regenerate the covers.')
