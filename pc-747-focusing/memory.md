# Identical moment jets and opposite focusing behaviour

We use [Theorem 1](proof.md) and the [bounded-density example](sharpness.md) for the self-consistent equation.

**Result.** For each sufficiently large integer $m$, two compactly supported smooth nonnegative initial fields agree pointwise in the angular modes $|n|<m$. The time jets of these modes coincide for $|n|+j<m$, where $j$ counts time derivatives at zero. At the same positive time $t=m^{-4}$, one spatial density at the origin is at least $c a m$ and the other at most $C a m^2\exp(-c' m^2)$. The amplitude $a>0$ is fixed and sufficiently small. The constants are independent of $m$.

Let $r=m^{-2}$. Denote by $g(y,\phi)$ the angularly unrestricted bump in the last paragraph of the sharpness proof, of height $a/r$. Set
$$
 g_{+}(y,\phi)=m^{-1}\sum_{k=0}^{m-1}g(y,\phi-2\pi k/m),\qquad
 g_{-}(y,\phi)=g_{+}(y,\phi-\pi/m).
$$
All rotations act on the heading alone. Both data have exactly the same spatial density as $g$, so $\|\rho(0)\|_\infty\le C a$ gives Theorem 1 for both. This is averaging at **initial time only**. The solutions are not obtained by averaging nonlinear evolutions.

The identity $\sum_{k=0}^{m-1}\exp(2\pi i n k/m)=0$ for $m\nmid n$ proves the mode assertion. In the notation $f_n=\langle e^{-in\theta} f\rangle$ the exact identity is
$$
 (\partial_t+n^2)f_n=-\tfrac12\big((\partial_1-i\partial_2) f_{n-1}+(\partial_1+i\partial_2)f_{n+1}\big)
 +\tfrac n2(f_1 f_{n-1}-f_{-1} f_{n+1}).
$$
For a derivative of order $j+1$ with $|n|+j+1<m$, every factor on the right after $j$ differentiations has index plus derivative order at most $|n|+j+1$. Induction proves the claim since the matching coefficients agree as functions of position.

For the plus solution repeat the reverse-path lower estimate at any terminal angle. The field is that of the entire plus solution. The $k=0$ term alone on the initial plateau contributes at least $ca/(mr)$, also after averaging in the terminal angle.

For the minus solution, a point in the support at angle $\phi$ must satisfy $|y+r^2 e_{\phi-\gamma}|\le C r^3$ for some $\gamma=(2k+1)\pi/m$. Hence
$$
 |y+r^2 e_\phi|\ge 2r^2\sin(\pi/(2m))-C r^3\ge r^2/m
$$
for large $m$. A reverse path starting at the origin could reach such a point only if the range of its lifted angle exceeds or equals $1/m$, since the integral of the velocity difference has length at most $r^2$ times that range. The drift contributes at most $Car$, and the remaining Brownian range has probability at most $C\exp(-c/(m^2 r^2))$ of exceeding $1/(2m)$ by the reflection bound. The initial amplitude is bounded by $a/r$ and the potential factor by $\exp(Car)$. This proves the upper bound with $r=m^{-2}$.

In particular any rule that gets just the listed jets, the query time and the position gives the same answer on both inputs. Its worst absolute error for the density is at least half the gap. Each fixed list can be held matched while the gap becomes arbitrarily large by increasing $m$. This statement concerns pointwise inference at times tending to zero. It does not exclude predictions at a fixed positive time, spatially averaged predictions or schemes observing additional information.
### One extra observable on this pair

Let $M$ be the common mass. A single dimensionless statistic of the initial data separates the two preparations:
$$
 A_m=M^{-1}\int\langle f_0(y,\phi)\cos(m(\phi-\arg(-y)))\rangle_\phi\,dy.
$$
The support avoids $y=0$. In the unrotated bump the angle from $e_\phi$ to $-y$ has absolute value at most $\arctan(2r/(1-2r^2))\le3r$ since $r<1/8$. A rotation by $2\pi k/m$ leaves the test unchanged and an additional $\pi/m$ reverses its sign. Thus $A_m^+\ge1-9/(2m^2)$ and $A_m^-=-A_m^+$. An absolute measurement error below $1/2$ permits selection by the sign for $m\ge4$. This identifies the preparation among these two candidates only. The statistic depends jointly on heading and position.
