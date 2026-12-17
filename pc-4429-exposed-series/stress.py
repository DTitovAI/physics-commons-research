"""Adversarial finite outer polytopes. This is an auxiliary check in dimension two."""
from series import F,sequence,norm2,energy,dot,radius
from random import Random
if not __debug__:raise RuntimeError('enable assertions')
lam=F(1,64)
# A tilt with a moving endpoint and a late cut after a long plateau.
seed=((1,1),F(2))
tiny=radius(lam,1)/4
rows=[seed,((1,0),tiny)]+[seed]*12+[((1,0),F(1,2)),((0,1),F(1,2))]
r=Random(173)
for _ in range(18):
 a,b=r.randint(1,12),r.randint(1,12)
 rows.append(((a,b),F((a+b)*r.randint(35,90),100)+1))
history=list(sequence(rows,2))
assert history[0][0]==(0,2)
assert history[1][0]!=(0,2) and history[1][1][0]==(0,2)
assert history[14][1][0]!=(0,2)
print('near tie retained and late cut resets the first anchor')
for n,(z,anchors) in enumerate(history,1):
 assert len(anchors)==n
 assert all(dot(a,z)>=b for a,b in rows[:n])
 for j,u in enumerate(anchors,1):
  assert norm2(u,z)<=F(1,2**(2*j+1))
  val=energy(u,anchors[:j-1],lam)
  assert val<=energy(z,anchors[:j-1],lam)
# Negative control. With no persistent tilt, tie-breaking the current
# endpoints of shrinking line segments can alternate indefinitely.
rows=[seed]
for j in range(1,15):
 # tighten the lower bounds on the two coordinates alternately
 rows.append((((1,0) if j%2 else (0,1)),F(1,4)-F(1,2**(32+j))))
out=list(sequence(rows,2))
unperturbed=[]
for j in range(2,15):
 l,rhs=rows[j-1][1],rows[j][1]
 if j%2:l,rhs=rhs,l
 unperturbed.append(min([(l,2-l),(2-rhs,rhs)],key=lambda z:energy(z,[],lam)))
assert all(abs(t[0]-u[0])>1 for t,u in zip(unperturbed,unperturbed[1:]))
assert max(z[0] for z,h in out[2:])<F(1,3) or min(z[0] for z,h in out[2:])>F(5,3)
print('alternating nearly equal endpoints kept on one side after both large cuts')
print('exact energy and retention estimates passed for',len(history),'stages')
