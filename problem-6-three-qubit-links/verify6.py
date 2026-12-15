from step import *
def eliminate():
 raw=memoryview(Path('basis.i8').read_bytes()).cast('b')
 class B:
  def __getitem__(self,i):return raw[i*64:i*64+64]
 data=json.loads(Path('eliminate.json').read_text())
 d=data[0]
 assert sign(d)>0
 s=[O]*64
 for m,a,b in data[1:]:
  assert sign((a,b))>=0
  if type(m)==list:
   i=m[0];M=m[1:];assert 1<=i<=5
   col=[scl(-1 if j<0 else 1,states[i][abs(j)])for j in M]
   verify_map(col,states[i],M)
  else:
   assert type(m)==int and 0<=m<665240+126
   col=vcol(m,B())
  for j in range(64):s[j]=add(s[j],prod((a,b),col[j]))
 assert s[1:]==[prod(d,z)for z in extra[1:]]
 assert sign(sub(prod(d,extra[0]),s[0]))>0
 print('G eliminated. Terms',len(data)-1,flush=True)
if __name__=='__main__':eliminate()
