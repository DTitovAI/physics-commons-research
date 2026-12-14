# A necessary unresolved heat flux above the planar law

The [multiplier](proof.md) also tests averaged equations. Use the same geometry and normalized integral. Let $U$ be a steady planar incompressible no-slip field with $\|\nabla U\|_2\le P$. Suppose
$$
 j=U\Theta-\nabla\Theta+q,\qquad
 \nabla\cdot j=0,\qquad \int j_y=J>0,\qquad
 \|\nabla\Theta\|_2^2\le J
$$
with $q\in L^2$. For example, take time-periodic smooth advection–diffusion and average in time, or additionally average out one periodic horizontal coordinate of a three-dimensional flow. Here $U$ consists of the retained mean components and $q$ is the retained velocity–temperature covariance. The prescribed wall values imply that space-time averaged thermal gradient energy equals mean current by integration over a period. Averaging the gradient then gives the displayed inequality. The velocity bound follows from the corresponding mean-square stirring budget by Jensen.

**Consequence.** Fix $K>0$ and suppose $P\le KJ^{3/2}$. With
$$
 B_K=1+2\sqrt{8\pi^2\sqrt 2 K},\qquad L=\log J\ge4B_K,
$$
one has
$$
 -\int q\cdot\nabla\beta\ge\tfrac12 J\log J,\qquad
 \|\nabla\beta\|_2\le B_K\sqrt J,\qquad
 \|q\|_2\ge\frac{\sqrt J\log J}{2B_K}.                               \tag{9}
$$
The signed measurement is explicit. Construct (5) of the main proof from $U$ with $\delta=1/J$ and $a=\sqrt{JL}/(8\pi)$.

Indeed (4) gives $I\le8\pi^2\sqrt 2 K J$, and (6) gives the second assertion. Equation (7) bounds the mean advection by $(\pi/2)a\sqrt L\sqrt J=JL/16$. Diffusion costs at most $B_K J\le JL/4$. The current tested against $\beta$ gives $JL=-\int j\cdot\nabla\beta$, so the residual must supply at least half. Apply Cauchy–Schwarz to obtain the norm bound. In particular any square-integrable divergence-free addition to $q$ with zero mean vertical flux is invisible to this test.

The result constrains a heat-flux closure if the full two-thirds power is achieved. It does not identify the residual from $U$ alone. The tensor stress and the two-point Navier–Stokes hierarchy in [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) have different equations. No closure there is claimed.

## Testing before the time average

There is a different necessary condition when only time is averaged. Consider a smooth planar time-periodic velocity and a smooth temperature of the same period satisfying $\partial_tT+\nabla\cdot j=0$, $j=uT-\nabla T$, with the boundary conditions of [the main theorem](proof.md). Write $\langle \cdot\rangle$ for normalized time average, and $\|\cdot\|_2$ here for space only. Suppose
$$
 \langle\|\nabla u\|_2^2\rangle\le P^2,\qquad
 J=\langle\|\nabla T\|_2^2\rangle,\qquad
 A=\langle\|\partial_t\psi\|_2\rangle,\qquad L=\tfrac23\log P\ge1.
$$
Fix the gauge $\psi(x,0,t)=0$.

**Time variation bound.** One has
$$
 J\le64\left(\frac{P+AL}{L^2}\right)^{2/3}.                          \tag{10}
$$
In particular $J\ge cP^{2/3}$ for a fixed $c>0$ requires
$A\ge P(c^{3/2}L/512-1/L)$. The temporal variation here is a property of a streamfunction in a fixed frame. It is not material acceleration. In a frame with stationary walls, $\|\partial_t\psi\|_2\le\|\partial_t v\|_2$ by the defining integral, so the same lower bound applies to the time average of the latter norm.

**Proof.** Testing the temperature equation by $T$ over a period gives mean bottom current $J$. Testing by the negative part and the excess over one gives $0\le T\le1$, since the time integrals of the corresponding total derivatives vanish. Take (5) from the main proof with the instantaneous streamfunction, $\delta=P^{-2/3}$ and a constant $a$ to be chosen. Testing the conservation law, with the bottom outward normal pointing down, gives
$$
 JL=\left\langle\int\nabla T\cdot\nabla\beta-H\partial_xT
                        -(T-1/2)\partial_t\beta\right\rangle .
$$
In this formula $\int$ acts on all three terms. Indeed the temporal integral of $\partial_t\beta$ vanishes. The coefficient of $\partial_t\psi$ in $\partial_t\beta$ has absolute value at most $2|\psi|/(a^2m+\psi^2)\le1/(a\sqrt m)$. Thus the last term costs at most $A\sqrt{1+L}/(2a)$. Estimate (4) of the main proof is linear in the instantaneous gradient norm of the velocity, so its time average is bounded with $P$ by Cauchy–Schwarz. Taking space-time norms in (6)–(7) gives
$$
 JL\le\sqrt J\left[
 2\left(\frac{\pi P\sqrt{1+L}}a\right)^{1/2}
 +\sqrt{\delta^{-1}-1}+\frac{\pi}2a\sqrt L\right]
 +\frac{A\sqrt{1+L}}{2a}.
$$
Set $R=(1+AL/P)^{1/3}$, $S=P^{1/3}L^{1/3}$ and $a=R P^{1/3}L^{-1/6}$. As $R\ge1$ the bracket is at most $7RS$ by the same three bounds. Since $A\le PR^3/L$ the last term is at most $R^2S^2/L$. Thus $X=\sqrt J L/(RS)\ge0$ obeys $X^2\le7X+1$, so $X<8$, proving (10).

This leaves unrestricted unsteady transport open. If $A=O(P/L)$ the steady upper order persists. Even $A=o(P L)$ precludes transport comparable to $P^{2/3}$. The point of the calculation is to isolate the extra term that a direct extension of the steady test would need to control.
