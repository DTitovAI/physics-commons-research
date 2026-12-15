from shells import *
import json
out={}
for n in [532,743,752,812,912,972,1382,2000,2832,4352]:
 e,f=min((float(get(np.load(f))[0]),f) for f in (home/'scans').glob('*-%d.npy'%n))
 if n==972:f=home/'scans/nt-972.npy'
 x=np.load(f)
 print(n,f.name,round(get(x)[0],9))
 out[str(n)]=[[format(v,'.18g') if abs(v)>1e-18 else '0' for v in p] for p in x]
path=Path('generated.json')
path.write_text(json.dumps(out,separators=(',',':'))+'\n')
