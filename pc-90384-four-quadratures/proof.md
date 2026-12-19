# Arbitrarily many orthogonal Schwartz partners for any four quadratures

Denis Titov · Independent researcher · [PC-90384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90384)

## Theorem

Suppose the measured lines in the real plane, after a common determinant-one change of coordinates, have integer representatives except possibly for **one** line. For every positive integer $d$ there are $2^d$ orthonormal Schwartz functions whose quadrature densities agree exactly on **each** of the given lines. An explicit energy bound is in [energy.md](energy.md). The [limitation with two irrational lines](barrier.md) concerns only a fixed recipe acting on a freely varying seed.

In particular the finite-energy assertion holds for **every set of at most four directions**. It also holds for families of unbounded finite cardinality satisfying the hypothesis, including any finite list of rational slopes together with one completely arbitrary slope. This is a partial answer to the arbitrary finite-family question of [Fang and Hou, §5.4](https://arxiv.org/abs/2612.01046).

Use $X_r=aQ+bP$ for the column $r=(a,b)^t$, $Q=x$, $P=-i\partial_x$. Rescaling a column just rescales the outcome. For $S\in SL(2,\mathbb R)$ use a unitary $U$ preserving Schwartz space with $U^*X_rU=X_{Sr}$, by factoring $S$ into rotations and reciprocal dilations. These are implemented by oscillator rotations and argument rescaling, respectively. Thus one applies $U$ to the states constructed in the new coordinates. Any triple can be carried to slopes $0,1,\infty$ by choosing the cyclic order so that the projective map has positive determinant, then rescaling to determinant one. Lists with fewer entries can be enlarged first. This step and the lattice readings below use the background in [Zhang and Cui, §§5–6](https://github.com/DelicateNorman/finite-energy-homodyne/blob/4a91e1fd6598535bb9f6602fe3bd450eb78c1d59/proof.md).

Work now with a nonempty finite set $R$ of nonzero integer columns and one extra real column $s$ parallel to none of them. We can add an unused extra direction if necessary, or choose a lattice direction when there is only one line.

## 1. Separation on the integer directions

Put $\ell=\sqrt{2\pi}$ and $W_y=e^{i\ell X_y}$. In position coordinates
$$
 W_{(a,b)}\psi(x)=e^{i\ell a(x+\ell b/2)}\psi(x+\ell b),
 \qquad W_r W_y=e^{-2\pi i\det(r,y)}W_yW_r.
$$
Let $N=(3^d-1)/2$ and
$$
 L=\max_{r\in R}(|r_1|+|r_2|),\qquad D_-=\min_{r\in R}|\det(r,s)|,\quad D_+=\max_{r\in R}|\det(r,s)|,
 \qquad \lambda=\frac1{4N D_+},\quad w=\frac{\lambda D_-}{4L}.
$$
Here $D_->0$. Choose a unit seed $\psi$ whose Zak transform
$$
 Z\psi(t,u)=\sqrt\ell\sum_{n\in\mathbb Z}\psi(\ell(t+n))e^{-2\pi i n u}
$$
is smooth and compactly supported in $(-w,w)^2$ on the centered unit cell. The inverse Fourier series in $u$ gives its values on every position cell. Parseval gives unitarity. Decay of all Fourier coefficients and their $t$ derivatives to every power, together with vanishing near the cell edges, gives $\psi\in\mathcal S$.

For $r=(a,b)^t\in R$, $W_r$ acts there by multiplication by $(-1)^{ab}e^{2\pi i(at+bu)}$. Its spectral measure in the seed is supported in a closed arc of half-width $Lw$ in turns about $ab/2$. The spectral measures for
$$
 \psi_n=W_{n\lambda s}\psi,\qquad -N\le n\le N,
$$
are on arcs shifted by $-n\lambda\det(r,s)$. For distinct $n,m$ the absolute difference before reduction modulo one lies between $\lambda D_-$ and $2N\lambda D_+=1/2$. Thus all these arcs are pairwise disjoint, since $2Lw=\lambda D_-/2$.

The spectral law for $W_r$ is the pushforward under $x\mapsto e^{i\ell x}$ of the law for $X_r$. Taking inverse images gives pairwise separated supports in the **full** $X_r$ measurement, not just different modular laws. The packets are orthonormal. In every integer direction a superposition of these packets has density equal to the sum of their densities weighted by the squared absolute coefficients.

## 2. Exact cancellation on the extra direction

For two partners alone take $d=1$ and form
$$
 f_\pm=\psi_0/\sqrt2\ \pm\ i(\psi_{-1}+\psi_1)/2.
$$
They are orthogonal by the packet calculation. In the $X_s$ representation they are the seed multiplied by $1/\sqrt2\pm i\cos(\ell\lambda x)$, of equal modulus everywhere. No rationality condition on $s$ was used.

For the general construction, for each sign vector $\sigma\in\{-1,1\}^d$ use the trigonometric polynomial
$$
 P_\sigma(t)=\prod_{j=0}^{d-1}\left(2^{-1/2}+i\sigma_j\cos(3^jt)\right)
 =\sum_{n=-N}^N c_{\sigma,n}e^{int}.
$$
Its modulus is independent of $\sigma$ for every real $t$. In balanced ternary the digits $-1,0,1$ give unique sums $n$ in this range. Indeed reduction modulo three fixes the lowest digit, then induction applies, and the number of strings is $2N+1$. Thus each coefficient is exactly one product of digit coefficients. The digit vectors
$$
 (i\sigma_j/2,\ 1/\sqrt2,\ i\sigma_j/2)
$$
for the two signs are orthonormal and have equal entrywise moduli. Taking tensor products proves that the coefficient rows are orthonormal and all have the same absolute values at each $n$.

Finally take
$$
 f_\sigma=\sum_n c_{\sigma,n}\psi_n=P_\sigma(\ell\lambda X_s)\psi .
$$
The expansion gives orthonormality, Schwartz regularity and equality of the full laws on all lattice directions. The multiplier gives equality on $s$. In the units of the question these are exactly the densities $|F_\theta f_\sigma|^2$ after undoing the rescalings and the coordinate change. This proves the theorem.
