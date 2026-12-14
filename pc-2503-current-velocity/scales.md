# Spectral-model tests of the equilibrium velocity

All notation refers to the [main proof](proof.md). The examples below are statements about transport spectra. This appendix makes no claim to have derived the lines or altered links from a local Hamiltonian. The microscopic tests are separate calculations in [metal.md](metal.md), [cuts.md](cuts.md) and [channels.md](channels.md).

## 1. Strong elastic scattering with a controlled high-frequency end

Let $y=b\omega$ and $r=\tau/b\le1/10$, with $r>0$. Consider the broadened current law

$$
 d\kappa=\frac{U^2r}{\pi}\frac{\chi(|y|)}{1+r^2y^2}\,dy,
$$

where $0\le\chi\le1$ is nonincreasing and equals 1 on $[0,20]$. It may cut off the line at arbitrarily high energy, including beyond the line width $1/r$. Here $U$ normalizes the intraband line. The claim is

$$
 \frac{r}{10}U^2\le v^2\le r U^2. \tag{8}
$$

Thus the proposed speed loses exactly the square-root scale in this class. The lower estimate on $v$ is essential to this check.

Write $h(y)=\phi(y/2)$ and $H=\int h(y)\chi(|y|)/(1+r^2y^2)\,dy$. By expanding $1/\sinh u$ into odd exponentials and integrating on each half-line,

$$
 \int h(y)\,dy=\pi^2,\qquad \int y^2 h(y)\,dy=2\pi^4.
$$

Here one uses $\sum_{m\ {\rm odd}>0} m^{-2}=\pi^2/8$ and $\sum_{m\ {\rm odd}>0}m^{-4}=\pi^4/96$. The loss from the height factor is at most $r^2 y^2$ and the cutoff loss at most $y^2/400$. Hence

$$
 \pi^2\ge H\ge\pi^2[1-2\pi^2(r^2+1/400)]>\tfrac34\pi^2,\qquad
 V^2=U^2 r H/\pi.
$$

The normalized midpoint measure in variable $y$ has density at least $3/(4\pi^2)$ on $[-1,1]$. Indeed $\sinh(1/2)<3/5$ by its series, so $h(y)\ge5/6$ there. Also $\int y^2 d\mu\le 2\pi^2$, since the reweighting of $h$ by $\chi/(1+r^2y^2)$ decreases with $|y|$. This last fact follows by integrating the product of the two oppositely ordered differences in independent copies. Therefore $r_0/b^2=1/(b^2 a_1^2)\ge1/(2\pi^2)$, with $r_0$ the first chain resistance.

For every cut put $s_n=1/\sqrt{x_n M_n}$, $u_n=\sqrt{x_n/M_n}/b$. There are two possibilities.

* If $t=s_n b\le1$, (7) gives
$$
 2u_n\ge m(s_n)/b\ge\frac{3}{4\pi^2}\int_{-1}^1\frac{t}{t^2+y^2}\,dy
 \ge \frac{3}{8\pi}.
$$
Thus $u_n\ge 3/(16\pi)>1/(2\pi^2)$.
* If $s_n b>1$, then $u_n=(s_n b)x_n/b^2>r_0/b^2$ or at least the same lower bound.

Consequently $\ell/b\ge1/(2\pi^2)$ and $v^2\ge (3\pi/4)rU^2/(1+2\pi^2)>rU^2/10$. This calculation uses the line shape without a transport coefficient as input to (3). For comparison, the zero-frequency approximate identity in (2) gives $D=U^2\tau$ by continuity at zero. The upper side of (8) now follows from (1).

**Time-scale qualification.** Keep the physical temperature, the line with $r=\tau/b$ and the midpoint filter unchanged. For an auxiliary time $b'>0$ set $v_{b'}^2=V^2\ell/(b'+\ell)$. Then
$$
 b' v_{b'}^2-b v_b^2
 =\frac{V^2\ell^2(b'-b)}{(b'+\ell)(b+\ell)} .
$$
Thus for every $b'\ge b$ the fraction $D/10\le b'v_{b'}^2\le D$ holds too. The statement about the fraction supplies no preferred interpolation time. This does not assert the same lower bound on the unscaled squared speed when changing $b'$.

## 2. A weak link and an inactive reservoir

Set $a_j=a$ except $a_2=\gamma a$, $0<\gamma\le1$. Then $w_k=\gamma^{-2}$ for $k\ge1$ and

$$
 \frac{x_n}{M_n-1}=
 \frac{\gamma^2+(n-1)\gamma^4}{n a^2}.
$$

This decreases to $\gamma^4/a^2$. The continued fraction gives $D=V^2\gamma^2/a$ and the speed is $v^2=V^2\gamma^2/(ab+\gamma^2)$. The first bound in (1) is exact all the way to vanishing transport. This is an example of a small static commutator link, without identifying it with the Hubbard interaction.

If an active current measure per volume is unchanged and the total conserved covariance is multiplied by $N$, the probability measure, chain and $\ell$ are unchanged. Both $v^2$ and $D$ are divided by $N$. This test applies when the channel really equilibrates as one density. Adding separately conserved spectator charges would require the matrix treatment in the main proof.
