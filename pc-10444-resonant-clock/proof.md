# Weak pulses can miss every fixed state on a shrinking spherical detector

## 1. Model and result

Use exactly the two pulses and fresh cells of [Qian, #3058](https://github.com/OpenRSI-Foundation/physics-commons/issues/3058) in the three-dimensional unit ball. Set $a=\hbar/(2m)>0$, fix $\gamma>0$, and let $P$ be the full surface or a fixed measurable patch. With $F_t=\exp(ia t\Delta_N)$ for the Neumann Laplacian and $0<\epsilon<1$, put
$$
 B_\epsilon u(y)=\mathbf1_P(y)\epsilon^{-1}
       \int_0^\epsilon (1-s)u((1-s)y)\,ds,\qquad
 D=\cos\sqrt{\gamma\delta B_\epsilon^*B_\epsilon},\qquad K=D F_\delta .
$$
The factor $1-s$ is the square root of the normal-coordinate volume Jacobian. The first half-bin applies twice the free Hamiltonian to the surviving particle. On the second half the exchange Hamiltonian is $2\hbar\sqrt{\gamma/\delta}$ times the self-adjoint block matrix with off-diagonal entries $B_\epsilon^*,B_\epsilon$. A fresh ready cell has an excited space on the surface, measured in position. Taking the ready-to-ready block gives precisely $K$. Orthogonality of the first-excitation records gives the probability $\|K^j u\|^2$ of surviving $j$ bins for a normalized input. $D$ and $K$ are contractions for every depth and step size.

**Theorem.** Let $n$ tend to infinity through odd integers, with
$$
 \delta_n=\frac{8}{a\pi n^2},\qquad n\epsilon_n\longrightarrow0 .
$$
Then, for every fixed $u\in L^2$ of the ball,
$$
 \sup_{0\le j\delta_n\le T_n}\|K^j u-F_{j\delta_n}u\|\longrightarrow0
 \quad\text{if}\quad (1+T_n)\sqrt{n\epsilon_n}\longrightarrow0 . \tag{1}
$$
Here $K$ uses the parameters indexed by $n$. For each fixed finite sum of Neumann modes the left side is $O_u((1+T_n)\sqrt{n\epsilon_n})$. Thus the probability of *any* click, including all times and positions before the specified horizon, tends to zero. For example $\epsilon_n=c\delta_n^p$, $c>0$, $1/2<p<1$, has this behavior on every bounded time interval even though the exchange angle $\sqrt{\gamma\delta_n/\epsilon_n}$ tends to zero. The result for all $L^2$ inputs is strong convergence, without an operator-norm assertion.

## 2. Many near-returns in one angular channel

Fix a normalized low Neumann eigenfunction $u$ with angular factor $Y_{\ell m}$ of norm one, allowing the constant mode. Write $F_\delta u=\mu u$. In the same angular channel use orthonormal high modes
$$
 w_k(r,y)=c_k j_\ell(\alpha_k r)Y_{\ell m}(y),\quad
 j_\ell'(\alpha_k)=0,\qquad
 \alpha_k=\pi(k+(\ell+1)/2)+O_\ell(1/k).
$$
Here $j_\ell$ is a spherical Bessel function. To see existence at these centers, start with $j_0(t)=\sin(t)/t$, $j_1(t)=\sin(t)/t^2-\cos(t)/t$ and use $j_{\ell+1}=(2\ell+1)j_\ell/t-j_{\ell-1}$. The finite expansions give the leading terms $\sin(t-\ell\pi/2)/t$ and $\cos(t-\ell\pi/2)/t$ for $j_\ell,j_\ell'$ with remainders $O_\ell(t^{-2})$. The derivative has opposite signs at the two ends of intervals of radius $C_\ell/k$ for a sufficiently large constant and large $k$. Choose one root in each disjoint interval. Distinct eigenvalues give orthogonality. Positive normalizers satisfy
$$
 (c_k/\alpha_k)^{-2}
 =\alpha_k^{-1}\int_0^{\alpha_k}|t j_\ell(t)|^2\,dt\longrightarrow1/2
$$
by the same expansion and regularity at the origin.

Choose $2k+\ell+1=nh$, with $h$ positive, of the same parity as $\ell+1$, and at most $1/(2n\epsilon_n)$. Odd $n$ makes $k$ integral. The number of chosen modes $M_n$ is comparable to $1/(n\epsilon_n)$. Their centers are $\pi n h/2$, and uniformly over these modes
$$
 a\delta_n\alpha_k^2=2\pi h^2+O_\ell(\delta_n),\qquad
 \alpha_k\epsilon_n\le\pi/4+o(1).
$$
Indeed the difference of the squared root and squared center is bounded, independently of $h$. Also $B_\epsilon w_k=b_k\mathbf1_P Y_{\ell m}$ with $|b_k|$ bounded below by a positive constant independent of $n,h$ for large $n$. At $s=0$ the leading sine has modulus $1+o(1)$. Across the layer its argument varies by at most $\pi/4+o(1)$, keeping the same sign and modulus bounded away from zero. The radial denominator cancels against $1-s$ and the normalized remainder is uniformly $o(1)$. These statements are for each fixed $\ell$, which suffices.

## 3. Cancellation and a long recording window

Write $B_\epsilon u=b\mathbf1_PY_{\ell m}$ with $b=O_u(1)$. Set
$$
 z=-\frac{b}{\sum_k |b_k|^2}\sum_k\overline b_k w_k,\qquad v=u+z .
$$
Then $B_\epsilon v=0$ exactly, $Dv=v$ and $\|z\|=O_u(\sqrt{n\epsilon_n})$. The free pulse occurs first. Nevertheless
$$
 (K-\mu)v=D(F_\delta-\mu)z,\qquad
 \|(K-\mu)v\|\le C_u\delta_n\|z\|.
$$
Indeed the estimate on the phases and $|\mu-1|=O_u(\delta_n)$ bound each multiplier, and the modes are orthogonal. Telescoping powers of a contraction gives
$$
 \|K^j u-F_{j\delta_n}u\|\le(2+C_u j\delta_n)\|z\|.
$$
The correction is only a comparison vector. The physical input is the same $u$ for all $n$. Sum the estimates for a fixed finite combination. Such combinations are dense by separation of variables for the Neumann Laplacian. Approximation of $u$ costs at most twice the initial norm error, independently of the number of pulses. This proves (1). If a time lies inside a bin, round up by one bin for the upper bound on click probability. In particular the entire click subprobability on the retained window tends to zero in total mass.

## 4. Why the sequential limit differs

Use the whole sphere. For the same model [#3058, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/5eac1250fa723695333492f658bd4b9cd352bdbb/problems/PC-010444-surface-collision-detector/proof.md) takes the clock limit at fixed depth and **then** the layer limit. The first generator is $ia\Delta_N-\gamma B_\epsilon^*B_\epsilon/2$. The second is $G=ia\Delta$ with $\partial_n u=i\kappa u$, $\kappa=\gamma/(2a)$. The following contrast uses only the sequential survival conclusion.

In brief, at fixed depth the bounded perturbation gives the strong product limit by differentiating the contraction step on the Neumann domain. For the resolvent at $\lambda>0$ the form is
$\lambda\langle u,v\rangle+ia\langle\nabla u,\nabla v\rangle+(\gamma/2)\langle B_\epsilon u,B_\epsilon v\rangle$,
with first argument linear. Rotation by $-\pi/4$ gives uniform coercivity on $H^1$. On the collar, integrating the normal derivative and using Cauchy–Schwarz gives $\|B_\epsilon-\mathrm{Tr}\|_{H^1\to L^2(\partial\Omega)}=O(\sqrt\epsilon)$, the Jacobian error being $O(\epsilon)$ by the trace bound. The forms therefore yield resolvent convergence by subtracting the two variational equations. Contraction semigroup convergence gives the stated ordered survival law. Integration by parts identifies the Robin boundary sign.

Normalize $u(r)=1+i\kappa(r^2-1)/2$ by its $L^2$ norm. This fixed input belongs to the Robin domain and has nonzero trace. Green's formula gives
$$
 \left.\frac d{dt}\|e^{tG}u\|^2\right|_{t=0}
       =-\gamma\|\mathrm{Tr}\,u\|^2<0 .
$$
Thus at some fixed small $T>0$ the ordered limit has positive click probability. A second simultaneous sequence with $\gamma\delta/\epsilon\to0$ and that positive limiting probability is obtained by choosing the clock fine enough at each depth for the fixed $u,T$, also imposing $\delta<\epsilon^2$. The weak-angle condition alone cannot select a unique limit.

The argument does not conclude that a detector at fixed nonzero parameters never clicks, or that the infinite-record limit can be interchanged with the scaling limit. It does not refute the sequential theorem or classify general domains.
