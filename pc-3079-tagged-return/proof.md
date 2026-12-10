# Late-time local correlations in interacting chains with conserved particle order

Denis Titov · 11 December 2026

## Microscopic hypotheses and conclusions

Take an infinite one-dimensional lattice with on-site basis \(0,1,\ldots,q\), \(q\ge2\). A site is vacant or carries one of \(q\) distinguishable particle colors. Fix a finite range \(R\), real hoppings \(J_1,\ldots,J_R\) with at least one nonzero, and a real on-site energy \(h\). For each interval \([x,x+r]\), an occupied left endpoint can move into a vacant right endpoint. Keep the intermediate occupation bits fixed. Read all the colors in the interval from left to right and assign this list in the same order to the new occupied sites. Give the move amplitude \(J_r(-1)^m\) where \(m\) is the number of occupied intermediate sites. Include the reverse move with the same amplitude and the term \(h\sum_x n_x\). These prescriptions specify a translation-invariant quantum spin Hamiltonian with no free parameter depending on time or volume. The local move is a partial permutation between disjoint subspaces. A bound on the sum of interaction norms at a site is
\[
 J_{\rm loc}=|h|+\sum_{r=1}^R(r+1)|J_r|.
\]
For example a length-two move takes \((a,b,0)\) to \((0,a,b)\) with amplitude \(-J_2\), and takes \((a,0,0)\) to \((0,0,a)\) with amplitude \(+J_2\). The neighboring particle changes both the amplitude and which color arrives at the far endpoint. The observable in the first result reads these interacting colors.

Write \(p=q/(q+1)\), \(\varepsilon(k)=h+2\sum_rJ_r\cos(rk)\), \(B=\max\varepsilon-\min\varepsilon\), and \(v_+=\int_{-\pi}^{\pi}(\varepsilon'(k))_+\,dk/(2\pi)>0\). Use \(\hbar=1\). In every assertion the volume limit precedes the time limit.

1. **Color return.** At infinite temperature choose any one-site observable \(A(0)=0,\ A(a)=s_a\) diagonal in this basis, with real \(s_a\), \(\sum_a s_a=0\) and \(\sigma^2=q^{-1}\sum_a s_a^2>0\). Its connected autocorrelation satisfies
\[
 C_A(t)\sim \frac{\sigma^2p^2}{\sqrt{4\pi p(1-p)v_+\,t}}.
\]
In particular it tends to zero and exceeds a positive multiple of \(e^{-J_{\rm loc}t}\) at every sufficiently late time. For \(q=2,\ s=(1,-1),\ J_1=1,\ J_2=1/2,\ h=0\) the coefficient is \(2/(3\sqrt5)\). For the nearest-neighbor case \(J_1=1\) it is \(1/3\). The example with \(J_2=1/2\) has genuine three-site interactions.
2. **Occupation probes.** At any fixed finite inverse temperature \(\beta\ge0\), let \(A\) be any nonconstant real polynomial in finitely many \(n_x\), of multilinear degree \(d\ge1\) after imposing \(n_x^2=n_x\). Then \(C_A(0)>0,\ C_A(t)\to0\), and for every \(T>0\)
\[
 \sup_{t\ge T}|C_A(t)|\ \ge\ C_A(0)\exp[-(\pi/2)dBT],
 \qquad (\pi/2)dB\le \pi d J_{\rm loc}.
\]
The rate bound works at every finite temperature. The prefactor is the variance at that temperature. A further bound applies on the shorter interval \([T,2T]\).
3. **Mixed-field Ising cross-check.** For the different chain selected by the official Lean milestone, the spectral measure of its central \(Z\) has the rigorous lower bound \(\mu([-\delta,\delta])\ge\delta/(18\pi J)\) whenever \(0<\delta\le2\pi J\). Section 5 proves it directly. The decay and late-time envelope for that particular chain remain open here.

These are sufficient conditions for the public question. The registered comparator specializes to a prescribed mixed-field Ising Hamiltonian and probe. The first two assertions give a written answer to the sufficient-conditions question in another explicitly interacting family. The third addresses the registered model only at the level of its low-frequency weight. [Physics Commons catalogue, PC-3079](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3079) · [Registered package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-003079)

## 1. Finite boxes and a tagged-particle identity

Use finite open boxes centered at 0. Write a configuration with \(M\) particles as its ordered occupied set \(X\) and its color word of length \(M\). The Hamiltonian never changes this word. In a fixed word the sign for moving an endpoint past \(m\) occupied sites is exactly the sign in the ordered exterior product of \(M\) one-particle states. The restricted Hamiltonian is therefore the second quantization of the spinless hopping matrix with these amplitudes and on-site energy. The unitary connecting \(X\) to \(Y\) has amplitude \(\det U_{Y,X}\), where \(U=e^{-it h_1}\) and \(h_1\) is that one-particle matrix. The \(q^M\) sectors of this size have identical position dynamics.

In the tracial state, \(X\) has independent Bernoulli-\(p\) occupations. Conditional on \(X\), each position in the color word has an independent uniform color. The two-time occupation law is
\[
 {\mathbb P}(X,Y)=p^{|X|}(1-p)^{L-|X|}|\det U_{Y,X}|^2,\qquad |X|=|Y|,
\]
in a box of \(L\) sites. Define \(Q=N_{<0}(Y)-N_{<0}(X)\). The two readings of color at 0 have zero product average when they belong to different positions in the word, and average \(\sigma^2\) when they belong to the same position. The latter occurs exactly when site 0 is occupied both times and its left particle count is unchanged. Thus
\[
 C_A(t)=\sigma^2{\mathbb E}\,[n_0(Y)n_0(X)\mathbf1_{\{Q=0\}}].
\]
This identity retains the effect of collisions on a tagged color. A free position-density correlator alone does not compute it.

## 2. Full counting statistics and the long-time coefficient

Let \(P=\mathbf1_{x<0}\), \(E=|0\rangle\langle0|\), \(P'=U^*PU,\ E'=U^*EU\), \(V_\lambda=e^{i\lambda P'}e^{-i\lambda P}\), and \(M_\lambda=(1-p)I+pV_\lambda\). Summing principal minors via Cauchy–Binet, or taking the trace over exterior powers, gives the characteristic function \(\chi=\det M_\lambda\). The same identity with the two occupation insertions is obtained by taking the mixed coefficient in \(u,v\) of
\[
 \det\big[(1-p)I+p(I+uE')V_\lambda(I+vE)\big].
\]
Indeed the two added rank-one factors on exterior powers multiply the weights by \(1+u n_0(Y)\) and \(1+v n_0(X)\). [Klich's trace identity](https://arxiv.org/abs/cond-mat/0209642)

Diagonalize the pair of equal-rank projections \(P,P'\) by principal angles. In a two-dimensional angle block put \(\tau=\sin^2\theta\). The determinant of \(V_\lambda\) is one and its trace is \(2-4\tau\sin^2(\lambda/2)\). Shared directions contribute one, and orthogonal pairs use \(\tau=1\). Thus
\[
 \chi(\lambda)=\prod_j[1-4p(1-p)\tau_j\sin^2(\lambda/2)],\qquad
 \ell(t)=\sum_j\tau_j=\|(I-P)UP\|_{\rm HS}^2 .
\]
Each \(\tau_j\in[0,1]\) is a squared singular value of the crossing block.

Divide the mixed coefficient by \(\chi\) and call the quotient \(g\). For \(D=M_\lambda^{-1}\), differentiation gives
\[
 g=p\,{\rm tr}(D E'V_\lambda E)+p^2\big[
 {\rm tr}(D E'V_\lambda){\rm tr}(D V_\lambda E)
 -{\rm tr}(D E'V_\lambda D V_\lambda E)\big].
\]
The inverse exists and \(\|D\|\le(2p-1)^{-1}\) because \(p>1/2\) and \(V_\lambda\) is unitary. Each trace contains a rank-one factor. Since \(\|V_\lambda-I\|\le2|\lambda|\) and \(D-I=-pD(V_\lambda-I)\), uniformly in box size and time,
\[
 |g|\le C_p,\qquad
 g=p^2+p(1-p)|U_{00}|^2+O_p(|\lambda|).
\]

At fixed \(t\) the open boxes have a single cut at the origin. The powers in the series of \(U\) cannot connect sites distance \(d\) apart before order \(\lceil d/R\rceil\); their tail is bounded uniformly by \(\sum_{n\ge\lceil d/R\rceil}(|t|\|h_1\|)^n/n!\). Matrix entries converge to those of the infinite translation-invariant propagator \(u_{y-x}(t)\). This bound gives Hilbert–Schmidt convergence of the crossing blocks by summing the squared tail with multiplicity \(d\), after extending the cut matrices by zero. Their positive squares converge in trace norm. The determinant products therefore converge, and
\[
 \ell(t)=\sum_{m>0}m|u_m(t)|^2.
\]
In the endpoint formula extend the finite-box propagators by the identity outside the box and keep the same half-line \(P\). Strong convergence of the propagators and their adjoints gives strong convergence of \(V_\lambda,D\) (use the resolvent identity and the uniform bound on the inverse), and norm convergence of the evolved rank-one endpoint. Thus \(g\) and the local probability also converge. The fixed-time infinite-chain correlation is the usual limit of the local spin dynamics for bounded finite-range interactions.

The distribution with masses \(|u_m(t)|^2\) at \(m/t\) converges weakly to the distribution of \(\varepsilon'(k)\) for uniform \(k\). Its characteristic function is the momentum average of \(\exp(it[\varepsilon(k+\xi/t)-\varepsilon(k)])\), up to a harmless momentum reflection. Dominated convergence gives the claim. Parseval gives the exact second moment \(\sum_m m^2|u_m(t)|^2/t^2=\int|\varepsilon'|^2\,dk/(2\pi)\), hence uniform integrability and \(\ell(t)/t\to v_+\). Also \(u_0(t)\to0\). Indeed the energy pushforward of uniform momentum has an integrable density by changing variables on the finitely many monotonicity intervals of the nonconstant trigonometric polynomial.

Use Fourier inversion of \(Q\) at zero. In the integral of \(\chi(\lambda)g(\lambda)/(2\pi)\), set \(\lambda=z/\sqrt\ell\). For fixed \(z\), expansion of the product gives \(\chi\to e^{-p(1-p)z^2}\), since \(\sum_j\tau_j^2\le\ell\). Its absolute value on \([-\pi,\pi]\) is bounded by \(\exp[-4p(1-p)\ell\sin^2(\lambda/2)]\). After rescaling this is bounded by an integrable Gaussian independent of \(t\). The endpoint factor tends to \(p^2\). Integrating the Gaussian and multiplying by \(\sigma^2\) proves the first assertion. In the numerical example \(\varepsilon=2\cos k+\cos2k\); its critical values are \(3,-1,-3/2\) and its total positive variation is \(5\), so \(v_+=5/(2\pi)\).

## 3. Finite-temperature charge probes

Summing the \(q^M\) words puts the position variables in the grand-canonical free-fermion Gibbs state with momentum occupation
\[
 f_\beta(k)=\frac{q e^{-\beta\varepsilon(k)}}{1+q e^{-\beta\varepsilon(k)}} .
\]
The open-box one-particle matrices are compressions of the infinite Laurent operator, with their spectra in \([\min\varepsilon,\max\varepsilon]\). Finite-box covariances converge locally to this Fourier multiplier by polynomial approximation of the continuous Fermi function. Wick's rule then gives convergence of all fixed-time finite-degree position correlators. For finite \(\beta\), the covariance and its complement are strictly positive on every finite set. The local state is faithful, so \(C_A(0)>0\) for nonconstant \(A\).

A degree-\(d\) polynomial of densities contains at most \(d\) creations and \(d\) annihilations after normal ordering. In an energy eigenbasis it transfers at most \(d\) particles between one-particle energy levels. Its frequency transfers are in \([-dB,dB]\), uniformly in volume. For centered Hermitian \(A\), its connected correlation has a positive spectral measure with mass \(C_A(0)\): the finite-volume spectral weights are Gibbs weights times squared matrix elements. The same support and positivity persist in the limit. In a Wick expansion the terms connecting the two times contain cross-contractions with oscillatory integrals of \(f_\beta\) or \(1-f_\beta\); each tends to zero by the same energy change of variables as above. The remaining terms equal the disconnected product. This proves decay as well as the support property.

For any positive finite spectral measure supported in \([a,b]\), write \(C(t)\) for its Fourier transform, \(C_0=C(0)>0\), and \(m\) for its normalized mean frequency. The bounded analytic function \(F(z)=\int e^{iz(\omega-a)}\,d\mu/C_0\) on the upper half-plane has modulus at most one. Jensen's inequality on the real-frequency measure gives \(\log F(iy)\ge-y(m-a)\). The subharmonic Poisson inequality for \(\log|F|\) bounds its value at \(iy\) above by the Poisson integral of its boundary values. It also follows by first applying the bounded subharmonic inequality to \(\max\{\log|F|,-N\}\) and taking \(N\to\infty\). Since \(|C(-t)|=|C(t)|\), division by \(y\) and monotone convergence as \(y\downarrow0\) give
\[
 \int_0^\infty \log(C_0/|C(t)|)\,\frac{dt}{t^2}
 \le \frac{\pi}{2}\min\{m-a,b-m\}.
\]
The second endpoint follows by reflecting the measure. For support in \([-dB,dB]\) the minimum is at most \(dB\). Lower-bounding the integral on \([T,\infty)\) by the logarithm at the supremum times \(1/T\) proves assertion 2. Since \(B\le4\sum |J_r|\le2J_{\rm loc}\), the stated microscopic bound follows. The integral on \([T,2T]\) gives \(\sup_{[T,2T]}|C_A|\ge C_A(0)e^{-\pi dBT}\). Integrability also implies \(\log(C_A(0)/\sup_{[T,2T]}|C_A|)=o(T)\). The spectral measure used here is that of the local observable's energy *transfers*, whose finite bandwidth follows from the microscopic proof. [Facchi and Lonigro on logarithmic decay constraints](https://arxiv.org/abs/2309.03625)

## 4. A limit on uniform power-law claims

In the nearest-neighbor subfamily at infinite temperature take \(A_l=\sum_{j=0}^l(-1)^j{l\choose j}n_{2j}\), \(l\ge0\). Its connected two-time Wick integral is
\[
 \frac{p(1-p)}{(2\pi)^2}\int\!\!\int
 |1-e^{2i(u-v)}|^{2l}e^{it(2J_1\cos u-2J_1\cos v)}\,du\,dv .
\]
At all four saddles \(u,v\in\{0,\pi\}\) the amplitude vanishes to order \(2l\) (order zero if \(l=0\)). Nondegenerate stationary phase on the torus gives \(t^{-1-l}P_l(t)+O(t^{-2-l})\), with \(P_l\) a trigonometric polynomial of frequencies \(0,\pm4|J_1|\). At the unique highest-frequency saddle the Hessian is definite and a scalar multiple of the identity. Its order-\(l\) stationary-phase coefficient is nonzero: the \(l\)-fold Laplacian of the leading homogeneous polynomial \(2^{2l}(u-v)^{2l}\), in local coordinates, is a positive constant. No other saddle has this frequency. Consequently the supremum on every interval of length \(\pi/(2|J_1|)\) at late \(T\) is bounded above and below by positive multiples of \(T^{-1-l}\). Choosing large support can suppress arbitrarily many leading powers in this class of charge probes.

## 5. Low frequencies of the specified mixed-field Ising probe

Consider \(H=J\sum_i e_i,\ e_i=Z_iZ_{i+1}+X_i+Z_i,\ J>0,\ A=Z_0\) at infinite temperature. This is the local Hamiltonian of the registered milestone. Normalize the Pauli matrices to eigenvalues \(\pm1\). In the normalized trace Hilbert space on a periodic ring of \(N\ge5\) sites write \(L=[H,\cdot]\), and \(P_\delta=\mathbf1_{[-\delta,\delta]}(L)\). The Fourier transform of the positive unit-mass spectral measure of \(A\) is its autocorrelation. Both open and periodic center-site correlations have the same fixed-time infinite-volume limit by locality.

Set \(j_i=2Z_iY_{i+1}\). Direct commutation gives \([H,e_i]=iJ(j_{i-1}-j_i)\). For each ring momentum \(k\) denote \(N^{-1/2}\sum_x e^{ikx}O_x\) by \(O(k)\). Orthogonality of distinct Pauli strings implies
\[
 \|Z(k)\|=1,\quad \|e(k)\|=\sqrt3,\quad
 \langle Z(k),e(k)\rangle=1,\quad \|j(k)\|=2.
\]
Spectral calculus gives \(\|(I-P_\delta)e(k)\|\le\|Le(k)\|/\delta\le 2J|k|/\delta\) for \(k\in[-\pi,\pi]\). Cauchy–Schwarz now bounds \(\|P_\delta Z(k)\|^2\) below by \((1-2J|k|/\delta)_+^2/3\). Translation preserves each frequency subspace, so the low-frequency weight of \(Z_0\) is the average of these momentum weights. Take \(N\to\infty\). The measures converge weakly by fixed-time convergence of the correlations and continuity at zero. The closed-interval Portmanteau inequality transfers this lower bound to the limit. Integrating over \(|k|\le\delta/(2J)\) gives \(\delta/(18\pi J)\) for \(0<\delta\le2\pi J\).

In the same state \(C_Z(0)=1,\ |C_Z(t)|\le1\) and the even moments of orders two and four are \(4J^2,64J^4\), from \(\|[H,Z_0]\|^2,\ \|[H,[H,Z_0]]\|^2\). This establishes microscopic slow spectral weight for the specific probe. A smooth Gaussian frequency distribution can also have mass proportional to \(\delta\) at the origin. Consequently this estimate alone does not settle the large-time decay or the exponential-envelope milestone for the Ising chain. [Doyon on hydrodynamic projections](https://arxiv.org/abs/2011.00611)

## Relation to previous work and verification

Gamayun, Hutsalyuk, Pozsgay and Zvonarev derived spin diffusion and the diffusion constant for the nearest-neighbor infinite-repulsion Hubbard chain. That case and the diffusion mechanism are prior work. Here the local color-return proof applies to every nonconstant finite-range dispersion with the specified order-preserving signed moves, including the explicit three-site interaction, and directly controls the two occupancy insertions. The finite-temperature occupation bound uses another probe. For background on locality and on a different equilibration-time question see the references on the public card. [Nearest-neighbor spin diffusion](https://arxiv.org/abs/2301.13840) · [Review of operator bounds](https://arxiv.org/abs/2303.07386) · [Local equilibration time](https://arxiv.org/abs/2602.17638)

The calculations compare full physical-spin traces with exterior-power traces, finite-temperature charge correlations, tagged returns, and current determinants. A separate calculation takes four combinations of initial/final cuts, with and without the endpoint included. Subtracting the characteristic functions isolates both endpoint occupancies. The corresponding estimates of \(\sqrt{70}\,C_A(70)\) on 321 and 401 sites agree to ten decimal places and give \(0.29917524\); the analytic asymptote is \(0.29814240\). The checks of the mixed-field Ising model include the exact continuity equation, moments, and spectral weights on finite rings. Lean checks the abstract projection inequality and its squaring step. The infinite-volume proofs are analytic. [Full-spin and current checks](verify.py) · [Finite-size return check](return_control.py) · [Ising checks](ising.py) · [Lean lemmas](Projections.lean)
