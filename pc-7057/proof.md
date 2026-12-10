# The sharp order of uniform-copy ontic decoding under pairwise preparation uninformativeness

Denis Titov, Independent researcher. Quantitative follow-up to Physics Commons PC-7057.

## 1. Statement and comparison

Let $\psi_0,\psi_1$ be distinct unit pure states of a finite-dimensional system. Write $c=|\langle\psi_0,\psi_1\rangle|$ and $s=\sqrt{1-c^2}$. Prepare $n\ge1$ systems with independent fair labels $x_i\in\{0,1\}$, using the product state $v_x=\bigotimes_i\psi_{x_i}$. A joint ontological model assigns each word $x$ a measure $\mu_x$ on the same measurable space. For every finite joint POVM there are measurable probabilities of its outcomes given the joint ontic record $\omega$, reproducing its Born probabilities for each word. The response may depend on the full POVM. Myrvold's pairwise preparation uninformativeness condition (PUC) means that every pair of labels is conditionally independent given $\omega$.

Independently choose an index $I$ uniformly from the $n$ sites. The decoder sees $I$ and the complete record $\omega$ and guesses $x_I$. Let $R_n(c)$ be the supremum over admissible models of the least achievable error. The choice of two-dimensional span and overall phases does not affect this quantity. The theorem concerns the finite-collection experiment and exact Born statistics. Access to the complete ontic record is a mathematical hypothesis.

**Theorem.** For $1/\sqrt2<c<1$ and every $n\ge1$,
$$
 \frac1{72}\min\!\left\{1,\frac1{ns}\right\}
 \ \le R_n(c)\le\
 \min\!\left\{\frac{1-s}{2},\frac{\max\{6,2/s\}}n\right\}.
 \tag{1}
$$
The constants are explicit and may admit improvement. Thus the worst-case error has sharp order $\min\{1,(n\sqrt{1-c^2})^{-1}\}$, uniformly in $n,c$. Along a sequence of such state pairs, worst-case error tends to zero if and only if $n\sqrt{1-c_n^2}\to\infty$.

For fixed $c>1/\sqrt2$, the preceding verified milestone established uniform convergence to zero, with a sample-size estimate depending on a truncation parameter and multicolor hypergraph Ramsey numbers. Its single exceptional-site example already implies a lower bound $(1-s)/(2n)$. Our additions are the uniform finite-sample upper bound and a lower construction matching its dependence on $c$ as $c\uparrow1$. The proof below counts the sum of posterior error probabilities. It permits pairwise independent posteriors with higher-order correlations. H. Abdulsater established the qualitative milestone and explained the extra hypotheses required to infer a statement for a designated copy on one containing whole. [Previous submission and official verdict](https://github.com/OpenRSI-Foundation/physics-commons/issues/256) · [Previous proof, Theorem 1 and Propositions 1–4](https://github.com/hamzaab66/physics-commons-pc7057/blob/68233a16b02af1390dfd49c3f905bae4274fc503/proof.md) · [Myrvold, 2018, Sections V–VI](https://arxiv.org/abs/1803.04023).

## 2. An upper bound from quantum state exclusion

Put $\bar\mu=2^{-n}\sum_x\mu_x$ and $q_x=2^{-n}d\mu_x/d\bar\mu$. These finitely many measurable functions define the posterior law of $x$ almost everywhere. A finite set $S$ of pure preparations admits *perfect exclusion* if there is a POVM indexed by $x\in S$ with $\langle v_x,E_xv_x\rangle=0$ for every $x$. Zero effects are allowed.

**Support constraint.** Almost surely the set $S(\omega)=\{x:q_x(\omega)>0\}$ cannot be perfectly excluded. For each excludable nonempty subset choose one excluding POVM. Born reproduction and nonnegativity imply $q_x r_x=0$ almost everywhere for each matched outcome and word. There are only finitely many subsets and outcomes at fixed $n$. On the resulting common full-measure set, $S(\omega)$ cannot equal any of those subsets, since its chosen POVM would then have all response probabilities zero. This step holds for arbitrary measurable ontic spaces.

**Weighted spectral bound.** Given any such nonexcludable set of unit vectors and positive probability weights $q_x$, let $T$ be the matrix with columns $\sqrt{q_x}v_x$. Then its nuclear norm satisfies
$$
 \|T\|_1 < 2\|T\|_{\rm op}\le2.
 \tag{2}
$$
This is the weighted form of the known spectral sufficiency criterion for antidistinguishability. We include the argument to justify unequal posterior weights. The state exclusion SDP minimizes $\sum_x\operatorname{Tr}(E_x v_xv_x^*)$ over a compact set of POVMs. Its optimum is positive by nonexcludability. Strict primal feasibility and finite-dimensional duality yield a Hermitian $Y\le v_xv_x^*$ for every $x$, with positive trace. It has exactly one positive eigenvalue $\gamma$, since a two-dimensional positive subspace would meet $v_x^\perp$. Thus $Y=\gamma(ee^*-D)$ with $e$ unit, $D\ge0,\ De=0,\ \operatorname{Tr}D<1$. Write $v_x=a_x e+w_x$ with $w_x\perp e$. Testing on $e$ gives $a_x\ne0$. Given $z\perp e$, add a multiple of $e$ to $z$ to make it perpendicular to $v_x$. That multiple has modulus $|w_x^*z|/|a_x|$. Testing on this vector gives $w_xw_x^*\le |a_x|^2D$. Diagonalizing $D$, this implies $w_x=D^{1/2}t_x$ for some $\|t_x\|\le |a_x|$ (apply the inverse square root on its range). Split $T$ into its row along $e$ and $D^{1/2}$ times the columns $\sqrt{q_x}t_x$. The triangle inequality and $\|AB\|_1\le\|A\|_{\rm HS}\|B\|_{\rm HS}$ give
$$
 \|T\|_1\le(1+\sqrt{\operatorname{Tr}D})\Big(\sum_xq_x|a_x|^2\Big)^{1/2}
 < 2\|T^*e\|\le2\|T\|_{\rm op}.
$$
Finally $\|T\|_{\rm op}\le\|T\|_{\rm HS}=1$. [Johnston, Russo and Sikora, Theorem 5.1](https://arxiv.org/html/2311.17047) · [Bandyopadhyay, Jain, Oppenheim and Perry, state exclusion SDP](https://arxiv.org/abs/1306.4683).

**Varying the output overlap.** For each $0<u\le s$, put $b=\sqrt{1-u^2}\ge c$. Rephase the inputs so their overlap is real and positive. A physical channel maps them to a pure-state pair $\phi_0,\phi_1$ with overlap $b$. Indeed, choose environment states with overlap $c/b$. The maps $\psi_j\mapsto\phi_j\otimes e_j$ preserve the input Gram matrix, extend to an isometry with a sufficiently large environment, and discarding that environment gives the channel. Apply it separately to each site. An excluding POVM after the channel could be pulled back through its adjoint to exclude the original support. Thus (2) holds with $T$'s columns now equal to $\sqrt{q_x}\bigotimes_i\phi_{x_i}$. This deterministic support argument allows every $u$ on the same full-measure set.

**Estimating (2) from below.** Fix an admissible posterior $q$. At each site choose its more likely label $a_i$, breaking ties in a fixed way. Write $D_i=1_{\{x_i\ne a_i\}}$, $p_i=E_q D_i\le1/2$, $H=\sum_i D_i$, and $m=E_qH=\sum_i p_i$. In the column-index space take the unit vectors
$$
 f_0(x)=\sqrt{q_x},\qquad f_i(x)=\sqrt{q_x}(D_i-p_i)/\sqrt{p_i(1-p_i)}
 \quad(p_i>0).
$$
They are orthonormal by pairwise independence. In the physical output space take $h_0=\bigotimes_i\phi_{a_i}$, and obtain $h_i$ by replacing its factor at site $i$ by $(\phi_{1-a_i}-b\phi_{a_i})/u$. These vectors also form an orthonormal family. The partial isometry $\sum_j h_jf_j^*$ has operator norm one, so the real part of the sum of its matched matrix elements of $T$ is a lower bound for $\|T\|_1$. The elements are nonnegative and satisfy
$$
 \langle h_0,Tf_0\rangle=E_q[b^H]\ \ge b^m,\qquad
 \langle h_i,Tf_i\rangle
 =u\sqrt{p_i(1-p_i)}\,E_q[b^{H-1}\mid D_i=1]
 \ \ge u\sqrt{p_i(1-p_i)}\,b^{m-p_i}.
$$
The second identity uses that the physical matrix element vanishes if $D_i=0$. Pairwise independence gives $E_q[H-1\mid D_i=1]=\sum_{j\ne i}p_j=m-p_i$. Both inequalities are Jensen's inequality for the convex function $z\mapsto b^z$. Since $\sqrt{p_i(1-p_i)}\ge p_i$ and $b^{m-p_i}\ge b^m$, (2) yields, pointwise,
$$
 (1-u^2)^{m/2}(1+um)<2\qquad(0<u\le s).
 \tag{3}
$$
If $m\ge\max\{6,2/s\}$, choose $u=2/m$. Bernoulli's inequality gives $(1-4/m^2)^{m/2}\ge1-2/m\ge2/3$, while $1+um=3$. This contradicts (3). The conditional minimum error on a uniform index is $m/n$, attained by choosing its majority label. Integrate to obtain the second term of the upper bound. For the first term, given index $i$, the complete record can simulate the response to the optimal two-outcome quantum test on site $i$. Diagonalizing the difference of the two pure projectors on their span gives eigenvalues $+s,-s$, so the test succeeds with probability $(1+s)/2$ under the fair prior. The posterior majority decoder does at least as well as that randomized test. This proves (1)'s upper bound and supplies the sufficient sample size $\lceil\max\{6,2/s\}/\varepsilon\rceil$ for target error $\varepsilon>0$.

## 3. A joint model attaining the same order

Use $\psi_{0,1}=A|0\rangle\pm B|1\rangle$ on their span, where $t=B/A=\sqrt{(1-c)/(1+c)}$, $A=(1+t^2)^{-1/2}$, and $s=2t/(1+t^2)$. Let $k\ge1$. For every POVM on a block of $k$ such preparations, with probabilities $P(o|x)$,
$$
 \sum_o\min_x P(o|x)\ \ge\
 w_k=A^{2k}\,[2-(1+t)^k]_+^2 .
 \tag{4}
$$
Here $[y]_+=\max(y,0)$. To see (4), choose a minimizing word $x(o)$ per outcome, and form unit vectors in the direct sum of the physical spaces
$$
 U_z=\bigoplus_o (-1)^{x(o)\cdot z}\sqrt{E_o}\,|z\rangle .
$$
Completeness of the POVM gives $\|U_z\|=1$. The left side of (4) is the squared norm of $\sum_z A^{k-|z|} B^{|z|}U_z$. Separating $z=0$ and using the reverse triangle inequality proves (4). This common-mass estimate agrees with the quantum exclusion cost of the binary PBR ensemble. [Bandyopadhyay et al., analysis of the PBR ensemble](https://arxiv.org/abs/1306.4683).

Take a designated block of $k\le n$ sites. The ontic record reveals all exterior labels $y$. An independent coin erases the entire block with probability $w=w_k$, otherwise all block labels are also revealed. Given any record, its posterior is a product distribution, so it satisfies pairwise PUC. For an arbitrary joint POVM on all $n$ systems, fixing $y$ induces a block POVM by sandwiching its effects against the exterior product state. Put $a_o=\min_x P(o|x,y)$ and $C=\sum_o a_o\ge w$. For $0<w<1$, assign probability $a_o/C$ upon erasure and $(P(o|x,y)-w\,a_o/C)/(1-w)$ upon full revelation. These are normalized, nonnegative and reproduce every Born probability exactly. The construction below uses $0<w<1$. Each model can be extended to larger collections by revealing additional labels. Randomizing the designated block and recording its identity gives a permutation-symmetric finite version if desired. The Bayes error for a uniformly chosen index equals $wk/(2n)$.

Choose $k=\min\{n,\lfloor1/(2t)\rfloor\}$. In the specified range, $0<t<\sqrt2-1<1/2$, so $k\ge1$, $kt\le1/2$, and $kt^2\le1/4$. Then $(1+t)^k\le e^{1/2}<5/3$ and $A^{2k}\ge e^{-1/4}>3/4$, giving $w>1/12$. For $z\ge1$, $\lfloor z\rfloor\ge z/2$. Hence $\lfloor1/(2t)\rfloor\ge1/(4t)=1/[2s(1+t^2)]\ge1/(3s)$. It follows that
$$
 \frac{wk}{2n}\ge\frac1{24}\min\{1,1/(3ns)\}
              \ge\frac1{72}\min\{1,1/(ns)\}.
$$
This completes (1). The example realizes its error in a model for every finite joint POVM. At $n=1$, (4) gives $w_1=(A-B)^2=1-s$, hence $R_1(c)=(1-s)/2$ exactly. Along any sequence with $n s\to0$, take $k=n$. Then $nt\to0$, $(1+t)^n\to1$ and $A^{2n}\to1$, so $w_n\to1$. Thus $R_n(c)\to1/2$ in that regime. A candidate posterior satisfying pairwise independence alone would not establish these lower bounds.

## 4. Scope and example

At $c=0.90$ and $n=1000$, (1) gives a worst-case upper bound $6/1000=0.6\%$. At fixed overlap the lower model rules out any worst-case guarantee $o(1/n)$. For overlaps tending to one, a one-site obstruction gives a coefficient bounded by $1/2$, whereas the block obstruction grows on the scale $1/s$. The theorem concerns hidden preparation labels in an exact ontological model. The registered checker tests the earlier qualitative finite-collection milestone. The quantitative bounds in (1) require review as a written theorem. A predesignated label on a prescribed containing whole and physical access to an ontic record are outside their scope.

## Appendix. An independent proof of the fixed-overlap upper rate

Set $r=\lceil\log(2)/(-\log c)\rceil-1$. Three product words separated pairwise by Hamming distance at least $r+1$ have pairwise quantum overlaps of modulus at most $1/2$. Any three such unit vectors admit perfect exclusion. Indeed their Gram matrix $G$ is diagonally dominant. For each pair $i,j$ take a positive matrix on that pair having diagonal entries $|G_{ij}|$ and off-diagonal entries $G_{ij},\overline{G_{ij}}$. The remaining diagonal entries are nonnegative. Assign each pair matrix to its missing index and each remaining single entry to an index other than its own. This writes $G=\sum_i G_i$ with $G_i\ge0$ and $(G_i)_{ii}=0$. If $V$ has the three unit columns, the forms $(Vz)^*E_i(Vz)=z^*G_i z$ are well-defined on their span because $0\le G_i\le V^*V$. By polarization they give a POVM there, which extends to the full space. Outcome $i$ excludes preparation $i$.

Consequently a nonexcludable posterior support contains at most two words in a maximal subset separated by distances $r+1$ or greater. An excluding measurement on three support words would also exclude the entire support by assigning zero effects to the other words. Maximality covers the support by at most two Hamming balls of radius $r$. Choose one with posterior mass at least $1/2$. The distance $Z$ to its center satisfies $E Z\ge m$ and $\operatorname{Var} Z=\sum_i p_i(1-p_i)\le m$, by pairwise independence. If $m>r$, the one-sided Chebyshev inequality gives $1/2\le\Pr(Z\le r)\le m/[m+(m-r)^2]$. Solving the quadratic and including $m\le r$ gives
$$
 m\le r+\tfrac12(1+\sqrt{1+4r}).
$$
This also gives $R_n(c)=O_c(1/n)$. Its overlap dependence is weaker near $c=1$, where the spectral argument and the erased-block construction give (1).
