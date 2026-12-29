from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
s=Path('check.py').read_text()
def get(src):
 ns={'__name__':'variation'}
 exec(compile(src,'check.py','exec'),ns)
 return ns
t=s.replace('e=3*u*sq(D[0]-D[1])/1000','e=0*u')
assert t!=s
d=get(t)
print('No bias, (4,6,24)',d['box'](4,d['side'](6),d['side'](24)),flush=True)
assert d['box'](4,d['side'](6),d['side'](24))==('contact',(1,1,1))
for mode in ['alternate']:
 t=s.replace('S = 10**22','S = 10**20').replace('75*S//100','83*S//100').replace('S//1000:', 'S//1500:').replace('n//(2*step)','n//(3*step)').replace('S//2000:', 'S//2400:')
 d=get(t)
 f=StringIO()
 with redirect_stdout(f):d['run']()
 rows=f.getvalue().splitlines()
 assert rows[-1]=='PASS'
 print('Alternate partition and scale, packing boxes',sum(int(x.split()[-1]) for x in rows if x.startswith(('distinct','singleton','repeated'))),rows[-1])
