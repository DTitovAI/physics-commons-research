# Exact trine visibility at the projective boundary of spin-one steering

Denis Titov · Independent researcher

## Scope and prior work

[PC-1744](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1744) asks for a separation of projective and general measurements, with an asymmetric marginal. The existence question has a prior answer. Yu-Xuan Zhang and Jing-Ling Chen, [Two Constructive Results on Quantum Nonlocality](https://doi.org/10.5281/zenodo.24861735), pp. 2–3, Eqs. (3)–(7), give the spin-one example, a common projective model, a single trine obstruction and a compactness argument for finiteness. Their witness gives a score about 0.49424 at the hidden-state bound. The independent [issue 497](https://github.com/OpenRSI-Foundation/physics-commons/issues/497) has a [written derivation](https://github.com/youn34756-ship-it/PC-001744/blob/52c9b6abb623/Proof.md) using rotated trines and a sector integral, and a Lean verification of existence. We use that construction and integral. We do not claim priority for the separation.

We give the sharp visibility for a trine added to all projective settings, including an attaining common response for every rotated trine at once. We also give a [finite inequality](finite.md) with at most 9,684 settings and a specified trace-norm ball of full-rank, doubly asymmetric separating states on $2\times3$. All measurement settings refer to a single copy. We do not determine the threshold for arbitrary unsharp POVMs or resolve the two-qubit problem.

## 1. Setup

Use the Cartesian spin-one matrices $J_n=i[n]_\times$, with $[n]_\times v=n\times v$, and qubit Pauli matrices $\sigma_n$. Let
$$
 \rho_0=\tfrac16(I-\tfrac34\sum_{j=1}^3\sigma_j\otimes J_j),\qquad
 C_n=\tfrac12(I-nn^{\mathsf T}+J_n).
$$
The sum in $\rho_0$ squares to twice the identity minus itself by the Pauli rule. Thus $\rho_0$ has trace one and least eigenvalue $1/24$. The marginals are uniform. $J_n^2=I-nn^{\mathsf T}$ for unit $n$ and $C_n$ is the spin-$+1$ rank-one projector of $J_n$.

For Alice's projectors $(I-a\sigma_u)/2$, $a=\pm1$, Bob receives $I/6+a J_u/8$. The common model draws uniform $n$ on the sphere, uses state $C_n$ and answers $a=\operatorname{sign}(n\cdot u)$. The positive hemisphere has mass $1/2$, first moment $u/4$ and second moment $I/6$ under the full normalized area measure. Trivial outcomes are immediate. This covers all projective measurements on the qubit.

A trine has three coplanar unit vectors $u_i$ spaced by $120^\circ$ and effects
$$
             M_i=(I-\eta\sigma_{u_i})/3,\qquad 0\le\eta\le1.
$$
Bob receives $I/9+\eta J_{u_i}/12$. We use $v_i$ obtained by rotating $u_i$ through a right angle in the plane and test with
$$
 F_i=J_{u_i}-2\gamma(J_{u_i}^2-J_{v_i}^2).
$$
The summed quantum score is $\eta/2$, since $\operatorname{tr}(J_u J_v)=2u\cdot v$ and real symmetric matrices are trace-orthogonal to $J_u$.

## 2. What all the projective settings impose

For any hidden state $\tau$ set $j=(\operatorname{tr}\tau J_i)_i$, $|j|\le1$. The observed sign-spin correlation along every $u$ is $1/2$. Its hidden upper bound is the ensemble mean of $|j\cdot u|$. Averaging upper bounds over $u$ gives the mean of $|j|/2$. Thus equality holds, $|j|=1$ almost surely and the hidden states are $C_n$ by the simple top eigenvalue. Moreover, the continuous upper bound is exactly $1/2$ everywhere. Write $\nu$ for the direction law. Except at directions where the equator has mass, Alice must use the sign response. Almost every axis has zero equator mass by Fubini. Consequently for almost every $u$
$$
  \int |n\cdot u|\,d\nu=1/2,\qquad
  \int\operatorname{sign}(n\cdot u)\,d\nu=0 .
$$
For completeness, testing these identities against spherical harmonics by the Funk–Hecke formula kills every nonconstant harmonic of $\nu$. The odd coefficients use
$\int_0^1P_{2l+1}(x)\,dx=P_{2l}(0)/(2l+2)$ and the even ones use
$\int_0^1xP_{2l}(x)\,dx=-P_{2l}(0)/((2l-1)(2l+2))$ for $l\ge1$, by the Legendre recurrence. These are nonzero since $P_{2l}(0)=(-1)^l\binom{2l}l/4^l$. Polynomial density gives uniformity. This is the uniqueness argument of Zhang and Chen. The integration uses only the scalar bounds and requires no joint measurability in the setting.

## 3. Optimizing the response

Write $s$ for the length of the projection of $n$ into the trine plane and $x_i=n\cdot u_i$. The coherent score of outcome $i$ is
$$
 f_i=x_i-\gamma(2x_i^2-s^2).
$$
Let $S(\gamma)$ be the spherical mean of $\max_i f_i$. For $k=1/(2\gamma)\in(1/2,1)$ the mean over azimuth at fixed $s$ is
$$
 \frac{3\sqrt3}{\pi}\left(\frac{s}{2}-\frac{\gamma s^2}4
                      +\gamma(s-k)_+^2\right).                 \tag{1}
$$
Indeed in a sector of angle $\pi/3$ order the three projections from largest to smallest. Since the three sum to zero, the second beats the last and the first beats the second unless the last is below $-k$. At angle $\theta$ from the ray opposite the last direction, the difference of the top two projections is $\sqrt3s\sin\theta$ and their sum is $s\cos\theta$. The integral for always choosing the first is $\sqrt3(s/2-\gamma s^2/4)$. Switching adds
$\int_0^{\arccos(k/s)}\sqrt3s\sin\theta(2\gamma s\cos\theta-1)d\theta$ when $s>k$, giving (1).

With $z$ uniform on $[0,1]$ and $s=\sqrt{1-z^2}$, differentiation gives
$$
 \frac{\pi S'(\gamma)}{3\sqrt3}=-\frac16+
 \mathbb E[(s^2-k^2)_+]=-\frac16+\frac23(1-k^2)^{3/2}.
$$
Use
$$
 h=2^{-2/3},\qquad k=\sqrt{1-h^2},\qquad \gamma_*=\frac1{2k}.
$$
This zero minimizes the convex score. At it, using $\mathbb E s=\pi/4$ and the zero derivative, (1) reduces to
$$
 S_*=\frac{3\sqrt3}{\pi}\left(\frac\pi8-\frac{\arcsin h-kh}{2}\right)
     =0.490523023088\ldots .
$$
Thus even a single trine added to all projective measurements requires $\eta\le 2S_*$.

## 4. Sharpness, including the common ensemble

At $\gamma_*$, for each trine let Alice select a maximizing outcome, with arbitrary tie breaking on a null set. These are responses on the very same uniform ensemble as the projective model. Write $D_i$ for the winning cell, with coordinates $(x,y,z)$ relative to $u_i,v_i$ and the plane normal. Threefold symmetry gives mass $1/3$. Reflections in the two transverse coordinates preserve the cell, so its first moment is parallel to $u_i$ and its second moment diagonal. Its normal second moment is $1/9$ because all three cells have equal integral of the squared normal coordinate. The vanishing derivative says that the integral of $x^2-y^2$ on each cell is zero, by symmetry and almost-everywhere uniqueness of the winner. This makes all three second moments $1/9$. The first moment is $S_*u_i/3$ because the quadratic term integrates to zero. Hence
$$
 \int_{D_i}C_n\,d\nu(n)=I/9+S_*J_{u_i}/6.
$$
This is the required assemblage at $\eta_*=2S_*=0.981046046176\ldots$. Mixing with uniform answers proves sufficiency down to zero with the same hidden states. This attains the upper bound simultaneously for all orientations. The assertion extends to any invertible filter on Bob, including the asymmetric one below. Such a filter simply reweights the hidden probabilities by its success trace, normalizes the filtered states and leaves Alice's responses intact. The inverse operation gives the converse. The resulting test concerns trine visibility with noiseless projective data. State-space robustness is a separate statement.
