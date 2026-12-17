# Removing the direct error in rough subadditivity

Use the kinetic convention $-\Delta$ of [Lewin, Lieb and Seiringer, arXiv:1903.04046v2](https://arxiv.org/abs/1903.04046), abbreviated LLS. On $\mathfrak h=L^2(\mathbb R^3;\mathbb C^q)$ use gauge-invariant normal states of fermionic Fock space with finite expected number, kinetic energy and repulsion. Put $E[n]=F_{\rm GC}[n]-D[n]$, where $D$ includes the factor $1/2$. For a state write $T$ for its kinetic energy and $W$ for its expected pair energy minus $D$ of its own density. Write $G(n)=\int|\nabla\sqrt n|^2$ and $w(a)=a^{4/3}+a^{5/3}$. All constants can depend on $q$.

## Theorem

For $0<s\le1$, $a,b\ge0$, $\sqrt a,\sqrt b\in H^1$, one has
$$
 E[a+b]\ \le\ E[a]+Cs\int w(a)+Cs^{-2/3}\int b^{5/3}+C G(b+sa). \tag{M}
$$
This gives precisely the deletion proposed immediately after (65) on p. 28 of LLS. There is no support separation, extra physical spin, smallness of mass or assumption of smooth positive densities.

## Two independent inputs and one output

For two such states $A,B$ with one-particle matrices $\gamma_A,\gamma_B$ and densities $n_A,n_B$, there exists a state on the **same** $\mathfrak h$ with
$$
 n=(1-s)n_A+sn_B,\qquad T=(1-s)T_A+sT_B,
$$
$$
 W=(1-s)^2W_A+s^2W_B-s(1-s)X(A,B),\qquad X(A,B)\ge0. \tag{1}
$$
Indeed take the product on $\mathcal F_-(\mathfrak h\oplus\mathfrak h)$ using the ordered exterior tensor identification. The second copy carries the usual parity factor. Restrict to the subspace isometrically embedded by $f\mapsto(\sqrt{1-s}\,f,\sqrt{s}\,f)$, equivalently rotate both ports and trace out the unused port. This yields a normal gauge-invariant state. The one-body identity follows by separate gauge invariance, including the kinetic form by positive truncation.

For the pair formula expand the normally ordered product of two creations and two annihilations. Terms with unequal numbers of creations and annihilations in either input vanish. The four terms split between the inputs have two direct contractions and two exchanged contractions, each exchanged term with a minus sign from the CAR. The direct cross terms in the repulsion cancel the mixed term of $D[n]$. With the $1/2$ in the unordered pair sum the remaining exchange is
$$
 X(A,B)=\operatorname{Re}\iint\frac{\operatorname{tr}_{\rm spin}(\gamma_A(x,y)\gamma_B(y,x))}{|x-y|}\,dx\,dy.
$$
No factorization of a four-point function **within** either input was used. In natural orbitals with occupations $\lambda_i,\mu_j$, this is the sum with weights $\lambda_i\mu_j$ of
$$
 \iint \overline{g_{ij}(x)}\,g_{ij}(y)|x-y|^{-1}\,dx\,dy,\qquad
 g_{ij}(x)=v_j(x)^*u_i(x),
$$
nonnegative by the Fourier transform of Coulomb. The integrand summed absolutely before the Coulomb kernel is bounded by $\sqrt{n_A(x)n_B(x)n_A(y)n_B(y)}$. Its Coulomb integral is finite by the $L^{6/5}$ bound and Hardy–Littlewood–Sobolev. Here each density belongs to $L^1\cap L^3$.

For precision with unbounded observables, first do the CAR expansion for finite-rank one- and two-body tests. For bounded pair multipliers on an input truncated to at most $M$ particles, the two-body matrices are trace class, so finite-rank compressions tend to the claimed expressions. Use subnormalized number truncations, with the discarded sectors simply omitted. Their products increase as positive operators. Same-input terms acquire the other input's total retained probability. It tends to one. The mixed contractions converge by the density bound above, or by the trace norm convergence of the one-body matrices for bounded tests. Finally increase bounded pair multipliers to Coulomb. The same-input terms are finite by assumption. This justifies (1) even without a second number moment.

## Energy comparison

Take $A$ arbitrarily close to optimal for $a$. Use the grand-canonical upper bound LLS (29) at $b/s+a$ for $B$. The Lieb–Oxford bound gives $W_A\ge-C\int a^{4/3}$, $T_A\ge0$. Thus
$$
 (1-s)T_A+(1-s)^2W_A\le T_A+W_A+2Cs\int a^{4/3}.
$$
Also $s T_B+s^2 W_B\le s(T_B+W_B)+Cs\int(a+b/s)^{4/3}$ by Lieb–Oxford. To avoid an unnecessary low-density term, use the **quasi-free trial** in LLS §3.2–3.3 with this density, for which $W_B\le0$ and $T_B\le C\int(a+b/s)^{5/3}+CG(a+b/s)$ (fix the accuracy in the kinetic bound). Then simply $sT_B+s^2 W_B\le sT_B$. Insert into (1) and take the infimum. This proves (M).

## A two-sided version for a cell

More generally, whenever $z\ge(1-s)y$ and both $y$ and $r=z-(1-s)y$ have square root in $H^1$, use inputs of densities $y,r/s$. The same proof gives
$$
 E[z]\le E[y]+Cs\int y^{4/3}+Cs^{-2/3}\int r^{5/3}+CG(r). \tag{2}
$$
Notice that (2) permits a decrease at some positions. This is useful when comparing a density to a constant under exactly the same cutoff.
