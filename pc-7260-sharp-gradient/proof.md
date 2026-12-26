# Adding a density with sharp gradient cost and no direct Coulomb remainder

## 1. Result and relation to earlier work

For [PC-7260](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7260) let $a,b\ge0$, $\sqrt a,\sqrt b\in H^1(\mathbb R^3)$, with any fixed spin multiplicity $q\ge1$. Use the kinetic operator $-\Delta$ and Coulomb potential. Set
$$
 D[n]=\tfrac12\iint\frac{n(x)n(y)}{|x-y|}\,dx\,dy,\quad
 E[n]=F_{\rm GC}[n]-D[n],\quad G[n]=\int|\nabla\sqrt n|^2,\quad B_j[n]=\int n^{j/3}.
$$

**Theorem.** For all $0<t\le s\le1$,
$$
 E[a+b]-E[a]\le G[b+ta]-tG[a]
 +C_q\big\{s(B_4[a]+B_5[a])+s^{-2/3}B_5[b]\big\}. \tag{1}
$$
In particular $s=t=\varepsilon$ gives the literal bound in the question. The coefficient one on the positive gradient term is minimal, even if the subtraction is omitted. With that positive coefficient, the subtraction coefficient one is maximal. For every $0<\alpha\le1$ the smallest possible added-density power $\beta$ with old-density factor $\varepsilon^\alpha$ is $2\alpha/3$, even allowing an arbitrary fixed inverse power of $\varepsilon$ on the gradient. In particular $2/3$ is necessary in the literal case.

[LLS, Lemma 3 and the question after (65)](https://arxiv.org/abs/1903.04046) give the original setting. The deletion of the direct term **with an unspecified gradient constant** already appears in [my submission #2302 on PC-5582](https://github.com/OpenRSI-Foundation/physics-commons/issues/2302), file `mixing.md`, (M), version `01b19bbdcfbc74fa5fe6056d3765821e584ad326`. A related fermionic isometry for a different thermodynamic problem appears in [Willy Nilsson's #623](https://github.com/OpenRSI-Foundation/physics-commons/issues/623). Section 3 restates the needed mixing argument. The improvements here are an exact-gradient kinetic trial, the **signed** gradient difference in (1), independent parameters $t,s$ and the optimality results. We allow a nonsharp bulk constant.

## 2. Exact density at unit gradient cost

For every admissible $n$ we construct a positive trace-class contraction $\gamma$ on $\mathfrak h=L^2(\mathbb R^3,\mathbb C^q)$ with density $n$ and
$$
 {\rm Tr}(-\Delta)\gamma\le G[n]+Cq^{-2/3} B_5[n]. \tag{2}
$$
It is convenient to put $u=n/q$. If $\int u\le1$, use one copy of $|\sqrt u\rangle\langle\sqrt u|$ per spin. Otherwise let $R(x)$ be the first radius with $\int_{B(x,R(x))}u=1$. Continuity of the ball integral and the total mass ensure existence. Ball inclusion shows $|R(x)-R(y)|\le|x-y|$ even in the presence of empty annuli. Absolute continuity of the integral gives $\inf R>0$ for this density.

Fix a real smooth unit $L^2$ function $\phi$ supported in the ball of radius $1/4$. Attach to each point the unit vector
$$
 h_x(z)=R(x)^{-3/2}\phi((z-x)/R(x))\quad\text{in }L^2(dz).
$$
In each spin take the Gram kernel
$$
 \gamma_0(x,y)=\sqrt{u(x)u(y)}\langle h_x,h_y\rangle .
$$
This is a positive trace-class operator of trace $\int u$ by Hilbert–Schmidt factorization with kernel $\sqrt{u(x)}h_x(z)$. Its density is $u$. If the overlap is nonzero, $4|x-y|\le R(x)+R(y)\le 2R(x)+|x-y|$, so $|x-y|\le2R(x)/3$. Therefore
$$
 \int |\langle h_x,h_y\rangle|\,u(y)\,dy\le1.
$$
Symmetry and the Schur test on $L^2(u\,dx)$ imply $\gamma_0\le1$ by the isometry $v\mapsto\sqrt u\,v$ onto the support subspace. The kernel vanishes on its complement.

Differentiating the translated, dilated bump as an $L^2(dz)$ vector gives $\|\nabla_x h_x\|_2^2\le C/R(x)^2$ almost everywhere. Indeed the translation derivatives use $\nabla\phi/R$ and the scale derivative uses $-(3\phi/2+z\cdot\nabla\phi)/R$ in normalized coordinates, with $|\nabla R|\le1$. The lower bound on $R$ permits the Sobolev product rule. Since $h_x$ is real with constant norm the mixed derivative term vanishes. Hence the kinetic trace, computed by summing the squared derivative norms of the factor against an orthonormal basis in $z$, is
$$
 G[u]+\int u(x)\|\nabla_x h_x\|_2^2\,dx
 \ \le\ G[u]+C\int u(Mu)^{2/3}\ \le\ G[u]+C\int u^{5/3}.
$$
Here the centered ball maximal function satisfies $Mu(x)\ge1/(|B_1|R(x)^3)$. We used Hölder with exponents $5/3,5/2$ and the Hardy–Littlewood maximal theorem on $L^{5/3}$. Summing over the $q$ spins proves (2). The auxiliary variable $z$ only factors an operator on the original one-particle space.

Realize this contraction by independent Bernoulli occupations in its natural orbitals. The expected count is finite, so this defines a normal gauge-invariant quasi-free state. With $T$ the kinetic energy, $V$ the expected pair repulsion and $I=V-D[n]$, Wick's formula gives $I\le0$ by the nonpositive exchange term, as in [LLS, Section 3.3](https://arxiv.org/abs/1903.04046). The direct energy is finite by $n\in L^1\cap L^3$ and Hardy–Littlewood–Sobolev.

## 3. Keeping the exchange sign for an arbitrary first input

For gauge-invariant input states $A,B$ on fermionic Fock space over $\mathfrak h$ with finite mean count, kinetic and pair energies, write $n_i,\gamma_i,T_i,I_i$ for the corresponding quantities. Take their independent product on the Fock space over $\mathfrak h\oplus\mathfrak h$ using the ordered exterior tensor identification. In ordinary tensor coordinates the second annihilator carries first-copy parity. Restrict to the isometric image $f\mapsto(\sqrt{1-s}\,f,\sqrt{s}\,f)$ by a two-copy unitary rotation and partial trace over the complementary output. The resulting normal gauge-invariant state on the original space obeys
$$
 n=(1-s)n_A+sn_B,\qquad T=(1-s)T_A+sT_B,
$$
$$
 I=(1-s)^2I_A+s^2 I_B-s(1-s)X,\quad
 X=\operatorname{Re}\iint\frac{\operatorname{tr}_{\rm spin}(\gamma_A(x,y)\gamma_B(y,x))}{|x-y|}\,dx\,dy\ge0. \tag{3}
$$

Indeed, separate gauge invariance kills off-diagonal one-body terms and gives the linear one-body formula, also for kinetic energy by positive approximation. In the ordered product $c_x^* c_y^* c_y c_x$ expand the four factors with the two port amplitudes. Besides the two same-port terms, two direct terms give $n_A(x)n_B(y)+n_B(x)n_A(y)$ after summing spin. Two crossed terms have the opposite sign by one fermionic interchange and sum to minus twice the real part in $X$. All four mixed terms have prefactor $s(1-s)$. Integration with half the Coulomb kernel cancels the direct terms against the cross term of $D[n]$. No four-point factorization in the first input is required.

In natural orbitals $u_i,v_j$ with occupations $\lambda_i,\mu_j$, $X$ is the sum with weights $\lambda_i\mu_j$ of Coulomb quadratic forms on $v_j^*u_i$. These are nonnegative by the positive Fourier multiplier $4\pi/|k|^2$ and approximation in $L^{6/5}$. Absolute summation before integration is bounded, apart from the kernel, by $h(x)h(y)$ where $h=\sqrt{n_A n_B}\in L^{6/5}$. This follows from Cauchy–Schwarz and the same integrability as in Section 2.

For precision, first restrict each input to particle numbers at most $m$, omitting the tail without renormalizing. The reduced two-body operators are trace class, so the expansion on finite-rank tests extends by compression to bounded pair multipliers. In the pair energy each same-port term carries the retained mass of the other input. As $m$ increases these masses tend to one. The products and their output states increase as positive operators to the full states. For bounded nonnegative pair multipliers use monotone convergence for their second quantizations and trace-norm convergence of the truncated one-body matrices for the mixed contractions. Finally increase bounded truncations to Coulomb, using the integrable majorant for the exchange terms and positivity for the pair energies. This justifies (3) without assuming a second moment of particle count.

## 4. The gain from the old kinetic energy

Choose $A$ at density $a$ within $\eta>0$ of the infimum, and $B$ from Section 2 at density $r/s$ with $r=b+sa$. The output density is exactly $a+b$. Square roots of the sums are in $H^1$ by the Euclidean norm map. By (3), (2) and Lieb–Oxford $I_A\ge-1.64B_4[a]$,
$$
 \begin{aligned}
 E[a+b]-E[a]
 &\le \eta-sT_A-(2s-s^2)I_A+sT_B\\
 &\le \eta-sG[a]+3.28\,s B_4[a]+G[r]+Cq^{-2/3}s^{-2/3}B_5[r].
 \end{aligned} \tag{4}
$$
Here $T_A\ge G[a]$ by Hoffmann–Ostenhof. Both inequalities for $A$ are [LLS, (16)–(17)](https://arxiv.org/abs/1903.04046). Use $(x+y)^{5/3}\le2^{2/3}(x^{5/3}+y^{5/3})$ and
$$
 G[b+sa]\le G[b+ta]+(s-t)G[a],
$$
the latter from the gradient of the norm of $(\sqrt{b+ta},\sqrt{(s-t)a})$. Let $\eta\downarrow0$. This proves (1), including $s=1$ when the first port is discarded.

## 5. Optimality tests

**Gradient constants.** For mass at most one, $E[n]=G[n]-D[n]$ by the one-orbital trial with vacuum and the lower bound from nonnegative repulsion. Set $a=0$, $b=m f$, $s=t=1$ with $\int f=1$, $\sqrt f$ smooth compactly supported and $G[f]>0$. Divide by $m$ and let $m\downarrow0$. The direct term is quadratic and the bulk term is of order $m^{5/3}$, so the positive gradient coefficient must be at least one. For the negative coefficient take $b=0$, $a=mf$ and $s=t=1$. Any larger subtraction at positive coefficient one would force zero to be bounded above by a negative number for small $m$.

**Powers.** In the proposed family let $t=\varepsilon$, and allow old-density factor $\varepsilon^\alpha$, added-density factor $\varepsilon^{-\beta}$ and gradient factor $\varepsilon^{-\gamma}$, all with arbitrary finite prefactors. For $0<\alpha\le1$ set $s=\varepsilon^\alpha$ in (1). This proves sufficiency when $\beta\ge 2\alpha/3$ and $\gamma\ge0$.

For necessity, at fixed $f$ as above,
$$
 \lim_{L\to\infty}L^{-5/3}E[L f]=q^{-2/3}c_{\rm TF}(3)B_5[f]>0. \tag{5}
$$
In fact use Nam's lower kinetic bound and Lieb–Oxford in LLS (15), (17), and the quasi-free upper estimate from (20) and Section 3.3. At any fixed small kinetic tolerance the two errors of order $L$ and $L^{4/3}$ disappear after division. Sending that tolerance to zero squeezes the leading constant. Here $c_{\rm TF}(3)=3(6\pi^2)^{2/3}/5$.

Take $a=Lf$, $b=hLf$ for fixed $h>0$ and fixed $\varepsilon>0$. By (5) the claimed family would imply
$$
 \tfrac53 h\le(1+h)^{5/3}-1\le C\left(\varepsilon^\alpha+\varepsilon^{-\beta}h^{5/3}\right).
$$
Even a large fixed inverse power on the gradient disappears in the first limit. If $3\beta/2<\alpha$, choose $3\beta/2<d<\alpha$ and put $h=\varepsilon^d$. After division by $h$ the right side tends to zero, a contradiction. Necessity holds for all $\alpha>0$. We claim sufficiency only on $0<\alpha\le1$, which includes the exact question.

This proof uses the grand-canonical formulation throughout. It gives no sharp Thomas–Fermi bulk constant in (2) and makes no assertion about a pure fixed-particle-number version.
