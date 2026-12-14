# Exact low-temperature limit of the equilibrium infimum

This supplement proves (A3) of [the microscopic test](metal.md). It is important to bound the infimum from **below** even if the minimizing cut escapes all fixed moment orders. Infima of finite prefixes by themselves give only upper bounds.

## 1. Rescale the current measure

Write $y=b\omega$ and let $\widetilde\mu_b$ be the law of $y$ under the normalized midpoint measure of [the main proof](proof.md). In this supplement $a_j,w_k,r_k,x_n,M_n$ are computed in the **rescaled** coordinate. The $a_j$ are multiplied by $b$, the $w_k$ and $M_n$ are unchanged, and $r_k,x_n$ are divided by $b^2$. Hence
$$
 (\ell_b/b)^2=\inf_{n\ge1}\frac{x_n}{M_n-1}.
\tag{S1}
$$
By (D1) the density of this probability measure is
$$
 p_b(y)=\frac{\int\psi(u)\psi(u+y)K(u/b,(u+y)/b)\,du}
 {\iint\psi(u)\psi(v)K(u/b,v/b)\,du\,dv}.
\tag{S2}
$$
Here $\psi(u)=1/(2\cosh(u/2))$. Boundedness of $K$ and continuity at $(0,0)$ with $K(0,0)>0$ imply
$$
 p_b(y)\longrightarrow p_*(y)=\frac{h(y)}{\pi^2},
 \qquad h(y)=\int\psi(u)\psi(u+y)\,du=\frac{y/2}{\sinh(y/2)}.
\tag{S3}
$$
Use the continuous value $h(0)=1$. The last integral follows by setting $v=e^u$ and integrating $e^{y/2}/[(1+v)(1+e^y v)]$ on the positive half-line. Convergence is locally uniform in $y$ by truncating the $u$ integral, and $p_b\le C h$ for all sufficiently large $b$. In particular all moments converge.

There is a second, stronger consequence at the origin. Along **any** $s\downarrow0$, $b\to\infty$,
$$
 \int\frac{s}{s^2+y^2}p_b(y)\,dy\longrightarrow \pi p_*(0)=\frac1\pi=:c .
\tag{S4}
$$
Indeed on $|y|\le\delta$ the error from replacing $p_b(y)$ by $p_*(0)$ is bounded by $\pi$ times the uniform density error there. The probability tail contributes at most $s/\delta^2$ and the omitted constant-density tail at most $2sp_*(0)/\delta$. Take $\delta$ small, then $b$ large and $s$ small. No value of $D_b$ has been used.

## 2. All finite cuts of the limit law

The limit is the familiar squared-sech time correlator class, cf. [Parker et al., (24)–(25)](https://arxiv.org/pdf/1812.08657). We give the normalization explicitly. The substitution $v=e^u$ and the beta integral give $\int e^{zu}\psi(u)\,du=\pi/\cos(\pi z)$ for real $|z|<1/2$. Thus the moment generating function of $p_*$ is $\sec^2(\pi z)$. Put
$$
 F(a,y)=\frac{\exp[(y/\pi)\arctan a]}{1+a^2}
       =\sum_{j\ge0} Q_j(y)a^j .
$$
The product expectation $\int F(a,y)F(d,y)p_*(y)\,dy=(1-ad)^{-2}$ for small real $a,d$ follows by the cosine addition formula. Exponential moments justify differentiation there. Hence $Q_j/\sqrt{j+1}$ are orthonormal. The identity $(1+a^2)\partial_a F=(y/\pi-2a)F$ gives $y Q_j=\pi(j+1)(Q_{j+1}+Q_{j-1})$ with $Q_{-1}=0$. Consequently
$$
 a_j^*=\pi\sqrt{j(j+1)},\qquad
 w_k^*=\frac1{2k+1},\qquad r_{k-1}^*=\frac1{2\pi^2 k}\quad(k\ge1).
\tag{S5}
$$
At each fixed $n$, the recurrence coefficients converge by continuity of Gram–Schmidt at strictly positive definite moment matrices. Therefore
$$
 \lim_{b\to\infty}\frac{x_n}{M_n-1}
 =\frac{\sum_{k=1}^n(2k)^{-1}}{\pi^2\sum_{k=1}^n(2k+1)^{-1}}
 >c^2.
\tag{S6}
$$
The right side tends to $c^2$ by harmonic divergence and summability of the termwise differences. In particular the limsup in (S1) is at most $c^2$.

## 3. Cuts moving to infinity

Take any sequences $b_i\to\infty$ and $n_i\to\infty$. Both $x_{n_i}$ and $M_{n_i}$ diverge. Indeed each dominates the corresponding fixed prefix eventually, and the limits of those prefixes diverge by (S5). Put $T_i=x_{n_i}+M_{n_i}$.

We give the canonical system argument in detail to specify the endpoint convention. Use the trace-normalized continuity theorem in [Eckhardt, Kostenko and Teschl, §2, especially Proposition 2.3](https://arxiv.org/pdf/1412.0277#page=4). It states, in particular, that local uniform convergence of the Weyl functions off the real axis to the Weyl function of another trace-normalized system implies convergence of the integrated Hamiltonians on compact intervals. The Hamiltonian in this part is a two-by-two coefficient matrix, distinct from the fermion Hamiltonian.

For each fixed $b$ the rescaled measure has infinite support on a compact interval, in the sense of infinitely many spectral points. Indeed (S2) is positive near zero. Multiplication by $y$ has a bounded self-adjoint Jacobi matrix $J_0$ on the orthonormal polynomial basis. For $\operatorname{Im}z>0$ let
$$
 R=(J_0-z)^{-1}e_0,\quad
 R_0=m_b(z)=\int\frac{p_b(y)}{y-z}\,dy .
$$
This sign makes $m_b$ Herglotz, and differs from (B1). Write
$$
 E_k=(-1)^k R_{2k}/\sqrt{w_k},\quad
 O_k=(-1)^k R_{2k+1}/\sqrt{r_k},\quad O_{-1}=1.
$$
The even and odd rows of the resolvent equation are exactly
$$
 O_k-O_{k-1}=z w_k E_k,\qquad
 E_{k+1}-E_k=-z r_k O_k .
\tag{S7}
$$
The inhomogeneous term at row zero accounts for $O_{-1}$. Starting with $Y(0)=(1,m_b(z))^{\mathsf T}$, follow
$$
 \begin{pmatrix}0&-1\\1&0\end{pmatrix}Y'=z H_b Y.
$$
Alternate $H_b=\mathrm{diag}(0,1)$ for length $w_k$ and $H_b=\mathrm{diag}(1,0)$ for length $r_k$, starting at $k=0$. Thus $(O_{k-1},E_k)$ changes first to $(O_k,E_k)$ and then to $(O_k,E_{k+1})$. The trace is one. The interval is infinite because $w_k r_k=a_{2k+1}^{-2}\ge\|J_0\|^{-2}$ for fixed $b$. Moreover
$$
 \int Y^*H_bY=\sum_{k\ge0}(w_k|E_k|^2+r_k|O_k|^2)=\|R\|^2<\infty.
$$
These are exactly the hypotheses and normalization of (2.1)–(2.6) in the cited reference. In particular $m_b$ is this system's Weyl function.

The rescaled Hamiltonian $H_{b_i}(T_i u)$ has Weyl function $m_{b_i}(z/T_i)$ by a change of variable. By evenness and (S4) its value at every $z=i\alpha$, $\alpha>0$, tends to $ic$. This implies local uniform convergence to $ic$ on the upper half-plane. Indeed apply the Cayley transform to get a bounded family and use normality and the identity theorem, then invert the transform. The lower half-plane follows by reflection. The constant upper-half-plane function $ic$ corresponds to
$$
 H_*=\frac1{1+c^2}\begin{pmatrix}c^2&0\\0&1\end{pmatrix}.
$$
For example $(1,ic)^{\mathsf T}\exp(icz u/(1+c^2))$ is the integrable solution for $\operatorname{Im}z>0$. Now apply Proposition 2.3. The point $T_i$ ends the interval of length $w_{n_i}$, **before** the next $r_{n_i}$. It gives
$$
 \frac1{T_i}\begin{pmatrix}x_{n_i}&0\\0&M_{n_i}\end{pmatrix}
 =\int_0^1 H_{b_i}(T_i u)\,du\longrightarrow H_*.
\tag{S8}
$$
In particular $x_{n_i}/(M_{n_i}-1)\to c^2$. This step rules out a loss at a moment order growing arbitrarily fast with $b_i$.

## 4. Conclusion and scope

If the liminf in (S1) were below $c^2$, one could select a sequence of cuts with ratios uniformly below $c^2$ by a fixed gap. Pass either to a fixed index, contradicting (S6), or to indices tending to infinity, contradicting (S8). Combined with the limsup this proves
$$
 \ell_b/b\to 1/\pi,\qquad v_b^2/V_b^2\to 1/(1+\pi).
$$
With (D1) and (C3) this proves the speed limit in (A3) without inserting $D_b$. With the independent transport computation (D2),
$$
 \frac{V_b^2\ell_b}{D_b}\to1,\qquad
 \frac{b v_b^2}{D_b}\to\frac{\pi}{1+\pi}.
$$
The first ratio concerns the spectral envelope and the second the chosen interpolation. The numerical fraction in the second is specific to (3).

There is also a useful limitation. Holding $b$ fixed and sending the cut index to infinity in the same argument gives $x_n/M_n\to(\pi p_b(0))^2$ in rescaled units. Here $T=x_n+M_n\to\infty$ by boundedness of $J_0$, and ordinary continuity at zero suffices for (S4) with $c$ replaced by $\pi p_b(0)>0$. In the original units the limit is $(D_b/V_b^2)^2$ by (D1)–(D2). Thus the entire moment sequence really does encode the transport coefficient, although the infimum need not equal that limit. The finite-observable assertion (A1) avoids this dependence on the infinite hierarchy.

The proof of (S1)–(S8) uses only the midpoint formula (S2), a bounded nonnegative kernel continuous and strictly positive at the origin, compact energy support, and evenness of the resulting difference law. The all-temperature direction in (A1) requires a separate argument.

## 5. A finite-moment lower bound at every temperature

In this section use **unscaled** frequencies and the original coefficients of (3). The exact limit above is useful for sharpness, but for a nontrivial lower bound no low-temperature limit or high-order moments are necessary in this model. Put
$$
 A=a_1=\left(\frac{\|\mathcal L J\|_{\rm mid}^2}{\|J\|_{\rm mid}^2}\right)^{1/2}>0.
$$
For every $b>0$,
$$
 \ell_b\ge\frac{3}{4e A},\qquad
 v_b^2\ge\frac{V_b^2}{1+(4e/3)b A}.
\tag{S9}
$$
Here $e$ is the base of natural logarithms. The only extra hypothesis beyond the infinite-chain setup for this argument is that the normalized real midpoint current correlator $F(u)=\int\cos(u\omega)d\mu(\omega)$ is **pointwise nonnegative in real time**. Positivity of the spectral measure alone does not imply this. In the chain, (B5) and (D1) prove it directly:
$$
 F(u)=\frac{\int j(p)^2\left|\int e^{iuE}\psi(bE)A_p(E)\,dE\right|^2\,dp/(2\pi)}
 {C_b V_b^2}\ \ge\ 0 .
$$
Such a sign need not hold in the dimer example of §F. For the general argument, the second moment gives $F(u)\ge1-A^2u^2/2$. Hence, for $0<s\le A$, the Laplace transform in §2 of the main proof satisfies
$$
 m(s)\ge \int_0^{1/A}e^{-Au}(1-A^2 u^2/2)\,du
 =\frac1A\int_0^1 e^{-z}(1-z^2/2)\,dz=\frac3{2e A}.
$$
Every cut has $x_n\ge r_0=A^{-2}$ and $M_n\ge1$, so $s_n=(x_nM_n)^{-1/2}\le A$. By (7),
$$
 2\sqrt{x_n/M_n}\ge m(s_n)\ge\frac3{2e A}.
$$
Taking the infimum with the smaller denominator $M_n-1$ proves (S9). The only inputs for the lower estimate, once the sign is established, are the midpoint norm, its first commutator norm and the static susceptibility. By (S3)–(S5), $b A\to\pi\sqrt2$ in the chain. Thus already (S9) keeps a positive fraction of $V_b^2$ in the strong elastic-scattering regime. This estimate does not use the DC formula, the full moment sequence as input, or the canonical system continuity theorem.
