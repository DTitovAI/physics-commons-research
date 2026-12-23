# Power-law robustness of finite single-source self-tests of pure states

## 1. Statement and attribution

For the exact question [PC-90575](https://openrsi.foundation/openrsi-physics/commons/p/PC-090575/), see already [Han and Bu, arXiv:2612.30464v1](https://arxiv.org/abs/2612.30464), Theorem 1, especially (4). I prove a **robust extension**. I use their conditional geometry, phase comparison, common frame and extraction circuit. The changes concern the treatment of physical supports, transfer of errors through a joint event, and the two-party construction. The proof below includes the exact case.

**Theorem.** Fix a pure genuinely entangled state $\psi$ of $n\ge2$ parties of arbitrary finite local dimensions. There are finite lists of local projective inputs on that state, with no other source or observers, and constants $C_\psi<\infty$, $\epsilon_\psi>0$ with the following property. If a finite-dimensional realization by any state and local POVMs differs from the full target table by at most $\epsilon\le\epsilon_\psi$ in each entry, there are local isometries $V_i$ such that on **any** purification $\Psi$,
$$
\left\|(\otimes_i V_i\otimes I_E)\Psi
-\psi\otimes |+\rangle^{\otimes n}\xi_+
-\bar\psi\otimes |-\rangle^{\otimes n}\xi_-\right\|
\le C_\psi\epsilon^{\,2^{-8n}},\qquad
\sum_g\|\xi_g\|^2=1 .
$$
The flag kets are orthogonal. All ancillary registers and $E$ are allowed in the residual vectors. The constant may depend on the chosen fixed test, including its smallest *used ideal* event probabilities. It is independent of all physical dimensions, auxiliary spectra and ranks. The exponent is deliberately conservative.

Use the reduced supports as ideal spaces, embedding back into the requested spaces at the end, conjugating the embedding on the minus branch. Include arbitrary fixed finite lists of prescribed projective measurements on the supports. In a simultaneous projective dilation, applying one prescribed outcome before extraction gives the same estimate with that outcome applied to the ideal vector in each sector (conjugated for minus), without renormalization. The same holds for a designated tomographically complete frame per site. This extra assertion is used recursively. We make no operator-norm assertion on barely occupied directions and no uniform claim as $\psi$ changes.

A common local embedding for all settings exists by adjoining a pure pointer, extending the map $v\mapsto\sum_o\sqrt{M_{o|x}}v\otimes|o\rangle$ to a unitary for each setting and pulling back the pointer projections. Use a common pointer size with empty outcomes as needed. We work directly on this dilation. Each setting is used just once in a Bell trial. Products of incompatible projections below appear only in mathematical maps or estimates.

## 2. Error convention and amplitude matrices

Write $\simeq_k$ for a norm error $O_\psi(\epsilon^{2^{-k}})$, in vector norm, Hilbert-Schmidt norm of amplitude matrices, or absolute value for scalars. Bounds apply also at zero. At fixed target every sum over settings, ideal indices, factors, or flags has fixed finite length. Use the largest level $k$ for a sum. Multiplication by uniformly bounded operators on either side keeps the level. Inner products of bounded vectors obey the same rule. A squared-norm bound at level $k$ gives a norm bound at $k+1$. These rules follow from the triangle inequality and Cauchy-Schwarz. We never sum dimension-many separate error estimates.

Identify a vector across Alice versus everything else with its coefficient matrix $F$, rows on Alice. A remote operator acts by right multiplication by its transpose, with the same operator norm. The vector norm is $\|F\|_2$. We can use right multipliers of arbitrary rectangular size of uniformly bounded norm in a proof. They need not be experimental operations. In particular,
$$
 F\simeq_k G \ \Longrightarrow\ FD\simeq_k GD \quad(\|D\|_{\rm op}=O_\psi(1)).
$$
Conditioning on any of the finitely many fixed remote events of positive ideal probability changes an entrywise $O(\epsilon)$ error to $O_\psi(\epsilon)$ by marginalizing and dividing. An unused complementary outcome of ideal probability zero contributes $O_\psi(\sqrt\epsilon)$ in vector norm. Thus one can group it with an active outcome for a recursive test, then separate it for later comparisons.

Suppose a normalized conditional test $p$ has achieved the state and frame estimates at level $k\ge1$ on an entangled factor containing Alice. Other parties and projected systems can be included in the reference. Let $S_p$ be Alice's target support, $V$ her local isometry for this test. Put $v^+=v$, $v^-=\bar v$. Write $S_p^g$ for the corresponding subspace in a fixed ambient convention. Let $Z_g$ be the coefficient matrix of its sector residual across Alice's junk versus everything else in that residual. Define
$$
 W_g(v)= V^*(|v^g,g\rangle\otimes Z_g),\qquad v\in S_p.
$$
This is a matrix with physical Alice rows. Suppress $p$ where clear. Columns need not have unit norm. The following facts keep the error estimates independent of the physical devices.

* For each fixed $v$, $VW_g(v)\simeq_k |v^g,g\rangle\otimes Z_g$. Indeed, after the remote isometries, the rows of $VF_p$ are those of the ideal flagged vector up to level $k$. Contract the remote ideal registers with the matching remote flag and a dual Schmidt vector producing $v^g$, leaving remote junk untouched. There is a remote flag since the factor is entangled. In matrix language the remote contraction after remote extraction is just a bounded right multiplier of the original matrix. Its ideal Schmidt inverse on the support is fixed. This produces the displayed ideal matrix up to level $k$ from vectors in the range of $V$. Apply $VV^*$.
* Consequently columns of opposite signs are nearly orthogonal in Hilbert-Schmidt inner product, even after bounded right multipliers of compatible sizes. The full $F_p$ is, up to level $k$, a sum of $W_g(e_i)D_{gi}$ with bounded right multipliers and any fixed basis $(e_i)$ of $S_p$. To see this, expand the ideal vector in that basis and apply the adjoints of the isometries. Tensoring the corresponding remote basis coefficients and flags and applying the remote adjoints give the multipliers.
* A certified local outcome $Q$ with ideal projection $P$ satisfies $QW_g(v)\simeq_k W_g(Pv)$. Apply the same remote contraction to the outcome estimate. All three facts hold on right multiples by the norm rule. Coordinate changes in a sector use the corresponding conjugated coordinates.

**Additional probes.** For any extra Alice projection $Q$ labelled by ideal $P$ on the ambient space, even if $P$ does not preserve $S_p$, one has
$$
 \sum_g\|QW_g(v)\|_2^2\simeq_k \langle v,Pv\rangle. \tag{1}
$$
This is the weighted version of Han–Bu (B2). For the normalized target $\sum_i t_i|i\rangle|a_i\rangle$ on the tested factor let $r=\sum_i \bar v_i a_i/t_i$ for $v=\sum_i v_i|i\rangle$. Expand $|r\rangle\langle r|$ as a real linear combination of tensor products of remote frame outcomes. Such products span by local tomography. Its expectation against $Q$ in the Bell table is the right hand side to the specified error. On the extracted vector the remote combination acts as this rank-one positive operator with its sector conjugation. Indeed products at distinct sites can replace their factors one at a time, by commuting every still physical operator past the ideal operators on other sites. Each error is a one-site vector error times bounded norms. More explicitly, on the extracted space use the conjugated physical operators extended by zero off the isometry range. In a telescoping difference of products, move the single differing factor to the right on the unmodified extracted vector. This uses only operators at distinct sites. Pull back Alice's isometry, leaving remote flags, and evaluate $Q$ there. Cross terms vanish by the orthogonal remote flags. This proves (1). For the two-party blocks below we verify the needed mixed expectations separately.

Thus $Pv=0$ implies $QW_g(v)\simeq_{k+1}0$. If the compression is sharp on $S_p$, the kernel test for $I-Q$ on the range also shows $QW_g(v)\simeq_{k+1}W_g(Pv)$. For an ambient ray $u$ with nonzero projection on $S_p$, choose $v_0\in S_p$ with $\langle u,v_0\rangle=1$. For its physical outcome,
$$
 Q_u W_g(v)\simeq_{k+1}\langle u^g,v^g\rangle Q_u W_g(v_0). \tag{2}
$$
All constants come from fixed ideal choices. These estimates are for the full output including possible leakage.

## 3. Transport across a joint amplitude

Consider two descriptions $p,q$ at level $k$ as above. Assume a common unit $b\in S_p\cap S_q$, both dimensions at least two. For each sign $g$ require that
$$
 W_{p,g}(b)\simeq_k F_q D_g,\qquad \|D_g\|_{\rm op}=O_\psi(1). \tag{3}
$$
This is the essential weighted hypothesis. A bare inclusion of limiting support spaces would be insufficient. Section 6 constructs (3) using a joint event, and Section 5 uses a shared Schmidt label instead.

Include one ambient setting containing the ray $b$. It fixes the left side to level $k+1$ and on the right it compresses sharply to the same ray. Expand $F_q$ by Section 2 and apply this projection. For each fixed parent sign,
$$
 W_{p,g}(b)\simeq_{k+1}\sum_h W_{q,h}(b)D'_h,\qquad \|D'_h\|_{\rm op}=O_\psi(1). \tag{4}
$$
Here and below matrices in an inner product are taken with the same column space after the multiplications.

**Opposite signs.** We give the error argument for the phase comparison of Han–Bu, Appendix C. Set $v_x=W_{p,+}(x)$, $w_u=W_{q,-}(u)D'_-$ and $L(x,u)=\langle w_u,v_x\rangle_{\rm HS}$, conjugate-linear in the first slot of the inner product, hence bilinear in $x,u$. For any unit $s\in S_p\cap b^\perp$ and a child frame ray $u$, its ambient physical projection fixes $w_u$ to level $k+1$ by (1). The target projection kills $\langle u,b\rangle s-\langle u,s\rangle b$. Testing this kernel vector gives
$$
 L(s,P_u b)\simeq_{k+1} L(b,P_u s).
$$
It suffices to include as extra measurements a fixed list of ambient rays in $S_q$ spanning the Hermitian matrices there, since (1) works for all these extra outcomes. Extend the displayed relation by real linear combination to $P_u=uu^*$ for any fixed $u\in S_q$. If there are unit $s,t$ perpendicular to $b$ in the two spaces with $\kappa=\langle t,s\rangle\ne0$, put $u=b+\eta t$. We get
$$
 L(s,b)+\eta L(s,t)\simeq_{k+1}\bar\eta\kappa L(b,b)+\kappa L(b,t).
$$
The four choices $\eta=\pm1,\pm i$ imply $L(b,b)\simeq_{k+1}0$ by subtracting opposite choices.

Otherwise $s,b,t$ are orthonormal for any such pair. Measuring the ray $t$ shows $L(s,t)\simeq_{k+1}0$. Include the common three-ray Fourier measurement
$$
 u_j=(\omega^{-j}s+b+\omega^jt)/\sqrt3,\qquad \omega=e^{2\pi i/3},\quad 0\le j<3
$$
and its orthogonal complement. By (2), $Q_jv_s\simeq_{k+1}\omega^j Q_j v_b$ and $Q_jw_t\simeq_{k+1}\omega^j Q_jw_b$. The complement kills all four up to the same error. Resolving the inner product in this measurement gives $L(b,b)\simeq_{k+1}L(s,t)\simeq_{k+1}0$. For reversed signs conjugate the scalar equations.

Take the inner product of (4) with its opposite-sign summand. The distinct child summands have inner product negligible at level $k$ by Section 2. Thus the opposite summand has **squared** norm bounded at level $k+1$. We have proved
$$
 W_{p,g}(b)\simeq_{k+2} W_{q,g}(b)D'_g. \tag{5}
$$
The matrix on the left is independent of the child. In particular all the child kernel estimates on $W_{q,g}(x)D'_g$ remain available, including when its norm is tiny. There was no normalization by a sector weight.

## 4. A common isometry

Assume for every starting description $p$ that its target space and the spaces of its direct children in (3) span Alice's full ideal space $H$. Assume the full physical vector matrix at Alice is, to level $k$, a finite sum of starting matrices $F_p$ times bounded right multipliers. No disjointness is required. In our applications there is only one layer of comparisons per start.

Choose a common frame consisting of a coordinate basis and the bases obtained by replacing each pair with its real and imaginary plus/minus superpositions. The projectors span by taking differences. Rotate the frame so that each ray overlaps every one of the finitely many linking lines and also has nonzero projection on each participating space. A generic unitary does so. Each occurrence of a ray has a specified setting label.

Fix $p,g$. Use on the starting space $W_{p,g}$ and on each child the map $W_{q,g}(\,\cdot\,)D'_g$ from (5), denoting these maps collectively by $W_i$. Regard the argument as the sector coordinate $x^g$, so the maps are linear in that coordinate. For a frame outcome $(B,u)$ the coefficient matrix on the right side of (2) can be taken common to all these maps to level $k+2$. Indeed evaluating at the linking $b$ identifies the coefficients by (5) after division by the **fixed** nonzero $\langle u^g,b^g\rangle$. Choose the actual parent coefficient $A_{B,u}$ in the range of the physical outcome. Define
$$
 L_B(x^g)=\sum_{u\in B}\langle u^g,x^g\rangle A_{B,u}.
$$
On each participating subspace $L_B(x^g)\simeq_{k+2} W_i(x)$ by completeness of the physical measurement. All these maps therefore agree to level $k+2$ on a fixed basis chosen from the union, hence on every fixed vector. Write $L$ for one of them. Since $Q_{B,u}L_B(x^g)=L_B(P_u^g x^g)$ exactly, we have
$$
 Q_{B,u} L(x^g)\simeq_{k+2}L(P_u^g x^g) . \tag{6}
$$
This holds for any fixed word in the frame projections by telescoping at fixed ideal vectors.

For clarity, apply the reset of Han–Bu (D5)–(D7). With frame coordinates $e_j$, let $Q_j$ be physical coordinate projections. For $j>0$ take $X_j$ to be the reflection negative on the outcome for $(e_0-e_j)/\sqrt2$ and positive elsewhere, $X_0=I$. Use $Y$ negative on $(e_0-i e_1)/\sqrt2$. Put $U=-iX_1Y$, $B_h=(I+hU)/2$ for $h=\pm1$. The map
$$
 T=\sum_{j,h}|e_j^h,h\rangle\otimes B_h X_j Q_j
$$
is an exact isometry, since $U$ is unitary and $\sum_h B_h^*B_h=I$. On ideal sector coordinates $X_j$ resets level $j$ to zero and $Y e_0^g=gi e_1^g$ with signs interpreted numerically. By (6), $T L(x^g)\simeq_{k+2}|x^g,g\rangle\otimes L(e_0^g)$. Applying (6) also before this equality proves that $T$ intertwines every frame projection with its flagged ideal action on these columns to level $k+2$. Expand first the starting matrices and then the physical state as assumed. This proves the same vector intertwining on the **unconditioned** state. The isometry is common to all starting tests.

Perform this step at every site of the entangled factor. With the isometries applied, a product of frame projections, one per site, can be replaced by the corresponding flagged operators to level $k+2$ by the commutation argument of Section 2. Expand the ideal projector $P_\psi$ in products of these frames with real coefficients. In a flag sector with minus sites $J$, this expansion acts as $P_\psi^{T_J}$, the partial transpose. Its overall expectation is $1+O_\psi(\epsilon^{2^{-(k+2)}})$ by the original table. For a proper nonempty $J$ the largest eigenvalue is the largest squared Schmidt coefficient across the cut, strictly less than one. This follows from the one-dimensional eigenvalues $\lambda_i^2$ and two-dimensional blocks with eigenvalues $\pm\lambda_i\lambda_j$ for Schmidt amplitudes $\lambda_i$. For the two uniform flags we have the two desired pure projectors. The fixed positive spectral gap thus bounds the squared distance to their flagged sum. Projection and normalization give the state assertion at level $k+3$, with the frame assertion there too. Applying (1) to a prescribed projection and its complement now gives the prescribed-outcome assertion at level $k+4$, by expanding the input into its weighted columns. This last use relies only on the state and frame assertions just proved.

## 5. Two-party base

Use Schmidt coordinates $\sum_{j=0}^{d-1} a_j|j,j\rangle$ with all $a_j>0$. Include their measurements, with physical projections $P_j^A,P_j^B$. Off-diagonal probabilities give
$$
 \Psi\simeq_1\sum_j a_j\chi_j,\qquad
 \chi_j=P_j^AP_j^B\Psi/\|P_j^AP_j^B\Psi\|.
$$
Take a star of blocks $(0,j)$ for $j>0$. On each block use the test below with the outside outcome separate. The active sum $G$ for any block input agrees with the opposite coordinate membership test on $\Psi$ to level 1 by zero ideal mismatch. Consequently $G\chi_l\simeq_1 {\bf1}_{l\in\{0,j\}}\chi_l$ by applying the opposite coordinate projection to the relation and using the expansion. An active projection kills each inactive coordinate to this accuracy since it is a subprojection of $G$.

Write $\chi=a\chi_0+b\chi_j$, with $a,b$ the two amplitudes divided by $\sqrt{w}$, $w=a_0^2+a_j^2$. In this subsection write $\chi_1$ for $\chi_j$ within a block. For an arbitrary local outcome on one side and a bounded fixed real combination of active projections on the other, the expectation on $\Psi$ equals $w$ times the expectation on $\chi$ up to level 1. Inactive coordinates drop from both sides of the inner product by the preceding estimate. This includes the two coordinate outcomes as active projections. Thus the two-party tests are available on $\chi$ to level 1. In calculations on $\chi$ one may assign the outside outcome to the plus sign to form reflections. For the mixed expectations off the block one must first use the active labels.

**Three tilted tests.** Set $s=2ab$, $c=a^2-b^2$, $\rho=(1+s^2)^{-1/2}$, $\nu=s\rho$, $\gamma=2c\rho$. Bob has coordinate reflection $Z$ and flips $S_i$ targeting $X,-Y,(X-Y)/\sqrt2$, in standard Pauli notation. For each flip Alice uses $B_\pm$ targeting $\rho Z\pm\nu R_i^{\rm ideal}$ with $R_i^{\rm ideal}=X,Y,(X+Y)/\sqrt2$ respectively. Use the same coordinate labels for all three tests. The following supplies the error details for the tilted identity of Han–Bu (E4)–(E6).

Suppress $i$, let $H=(B_++B_-)/2$, $D=(B_+-B_-)/2$, $M=\gamma Z+2ZH+2SD$. Then $\langle M\rangle_\chi\simeq_1 4\rho$. With $C=\{Z,S\}/2$, $t=\nu^2$, $N=(M^2-(4+\gamma^2)I)/4$, direct use of $\{H,D\}=0$ and $H^2+D^2=I$ gives
$$
 N=\gamma H+\gamma CD+[Z,S]HD,\qquad
 \frac{(4+\gamma^2)^2}{16}I-N^2
 =4t^2 C^2+4(I-C^2)(D^2-tI)^2. \tag{7}
$$
Indeed the three terms anticommute pairwise, $[Z,S]^2=4(C^2-I)$ and $(HD)^2=-H^2D^2$. It follows that $\|M\|\le4\rho$. The left side of (7) is a polynomial of $M$ vanishing at $4\rho$, bounded above on its spectrum by a fixed multiple of $4\rho I-M$. Hence $C\chi\simeq_2 0$ and $(D^2-tI)\chi\simeq_2 0$, the latter by adding the bounded contribution with $C^2$ to the second term. Both relations extend to $\chi_l$ by Bob's coordinate spectral projections ($C$ commutes with $Z$). 

Put $R=\operatorname{sign}(D)$ with zero assigned plus. Then $(R-D/\nu)\chi_l\simeq_2 0$ by the scalar bound $\big|\operatorname{sign}(x)-x/\nu\big|\le |x^2-\nu^2|/\nu^2$. In $M/(2\rho)$ the terms $ZH/\rho$ and $cZ+sSR$ have squared norms on $\chi$ equal to one up to level 2 by the two relations above. Their real expectations sum to two to this accuracy. Adding their squared distances from $\chi$ when applied to $\chi$ gives
$$
 (cZ+sSR)\chi\simeq_3\chi .
$$
Since $S$ reverses the $Z$ label to level 2 on each $\chi_l$, projection onto each label gives $SR\chi_l\simeq_3\chi_{1-l}$, using $(1-c)a=sb$ and $(1+c)b=sa$. In particular $R_i\chi_l\simeq_3 S_i\chi_{1-l}$.

The cross expectations $\langle R_i S_j\rangle_\chi$ are available to level 2 by using $D_i/\nu$. They equal, to level 3,
$$
 s\,\mathrm{Re}\langle S_i\chi_0,S_j\chi_0\rangle .
$$
Indeed opposite $Z$ labels are nearly orthogonal after the flips, and the inner products for the two labels are conjugate up to level 3 by moving $R_i$ and $S_j$ past one another using the flip relation. The target real Gram matrix is that of orthonormal vectors and their normalized sum. Therefore $S_3\chi_l\simeq_4 (S_1+S_2)\chi_l/\sqrt2$ and the corresponding Alice identity holds by transfer. Let $L=(S_1+S_2)/\sqrt2$, $K=(R_1+R_2)/\sqrt2$. Then
$L^2\chi_l\simeq_4 L R_3\chi_{1-l}=R_3 L\chi_{1-l}\simeq_4\chi_l$.
Interchanging sites proves the same for $K$. This proves anticommutation on both vectors to level 4 without an operator estimate on the unknown support.

**Reading the two signs.** Put $U_A=-iR_1R_2$, $U_B=iS_1S_2$. On $\chi_0$ these unitaries agree to level 3 by transferring the two flips in reversed order. Each squares to the identity there to level 4 by anticommutation (use $U-U^*$). Each preserves the zero coordinate on $\chi_0$ to level 3 since it agrees with a remote operation. At each site use the exact isometry of Section 4 on the two coordinate labels with reset flip $R_1$ or $S_1$ and the indicated $U$; use the zero coordinate projection and its complement as the two labels. Thus $\chi_0$ maps up to level 4 to
$$
 |0,0\rangle\sum_g |g,g\rangle\xi_g,\qquad
 \xi_g=((I+gU_A)/2)((I+gU_B)/2)\chi_0 .
$$
Products with opposite flags have small norm by $U_A\chi_0\simeq_3 U_B\chi_0$ and $U_A^2\chi_0\simeq_4\chi_0$. The reset of $\chi_1$ gives the same residual with labels $1,1$ by the first flip relation. Normalize the combined residual at cost level 4. These estimates hold on either singly flipped vector as well: $R_1\chi_l\simeq_3 S_1\chi_{1-l}$ has Alice coordinate $1-l$ and Bob coordinate $l$, and the two controlled resets give $\chi_0$ up to level 3. For the second flip, $R_2=iR_1U_A$ gives on $\chi_0$ the sector coefficient $ig$ after reset. On $\chi_1$ use $R_2\chi_1\simeq_3 S_2\chi_0$ and $S_2=-iS_1U_B$, giving $-ig$. The Bob signs are reversed. This proves the frame estimates for the Pauli directions, with $D_i/\nu$ available in place of Alice's $R_i$. In particular the mixed expectations required for (1) follow using the active combinations established above, including the coordinate sum for the block identity.

Use level $k=8$ as a conservative bound for each block. For any starting block take all other blocks as children. By the remote coordinate contraction in Section 2, $W_{p,g}(0_{\rm coord})$ for the **unit** shared coordinate is a bounded right multiple of the amplitude matrix of $\chi_0$ up to level $k$. The latter is exactly a bounded right multiple of every child's matrix by opposite coordinate projection divided by the child's fixed coefficient $a$. This is (3). The original matrix is covered to level 1 by the starting matrices since each coordinate can similarly be isolated. The linking and frame settings of Sections 3–4 are ordinary extra settings in the same table. The blocks span, including for $d=2$ when there is just one. Sections 3–4 finish the base at level 12, within the budget 16.

## 6. Induction and the weighted joint event

Assume the theorem including frames and prescribed outcomes for smaller entangled factors. Fix a site Alice in a genuinely entangled $n$-site target, $n\ge3$. The following choice of ideal subspaces follows Han–Bu, Appendix F. Pick other sites Bob and Charlie. Let $R$ be the remaining sites, including Alice. Group them only in ideal linear algebra. For a Charlie bra $y$ let $\psi_y=\langle y|_C\psi$ and
$$
 M_y x=\langle x|_B\langle y|_C\psi\in H_R
$$
as a linear map of bras. Pick one orthonormal Charlie basis such that every $\psi_y$ is genuinely entangled among the remaining parties and $M_y$ has maximal rank $r$. To justify existence, for each cut of the remaining parties the image of the contraction cannot consist entirely of simple tensors for that cut. A linear space of simple tensors must have a common factor on one side: two vectors differing in both factors would have rank-two sum, and comparison with any independent pair fixes the same common side. This would factor the original state. Hence a nonzero minor polynomial witnesses each cut. A maximal-rank minor supplies one more polynomial. The bad sets have Haar measure zero for each basis vector.

For each $y$, the normalized $\psi_y$ is a parent. Choose an orthonormal basis $x_i$ of its Bob support and include the corresponding Bob setting in the full test, with the outside outcome separate. Prescribe its active projections in the parent. Let $\chi_i=\langle x_i|_B\psi$ be candidate children and $\phi_i=M_y x_i\ne0$. For every Charlie bra $z$,
$$
 M_z\ker M_y\subseteq{\rm ran}\,M_y.
$$
Otherwise the $r$ independent columns $M_y x_i$ together with an offending $M_z\ell$ would still be independent after perturbing the first $r$ columns to $M_{y+tz} x_i$ for small $t\ne0$. But $M_{y+tz}\ell=t M_z\ell$ contradicts maximality. Thus the $M_z x_i$ for all $z,i$ span all double contractions (their span includes $\operatorname{ran}M_y$). Further contractions show that the Alice supports of the children span her full space. Retain just those children whose Alice support is not contained in that of the parent. Together with the parent they still span. Each retained support contains the nonzero Alice support of $\phi_i$, shared with the parent, hence has dimension at least two. In a product child apply induction just to the entangled factor containing Alice and put all others into the reference. Its Alice support is the required one.

**Proof of (3).** Use physical projections $X_i,Y_y$ at Bob and Charlie. The unnormalized joint event $\Omega=X_iY_y\Psi$ is also $Y_y X_i\Psi$. At level $k=8(n-1)$, applying the parent isometries to $\Omega$ gives the sum in matching flags of
$$
 |x_i^g\rangle_B\otimes\phi_i^g\otimes\xi_{p,g},
$$
including the parent flags on all tested sites. Indeed the probability normalization of the parent cancels against the target contraction and the prescribed-outcome estimate applies to $X_i$. Choose any fixed unit $b$ in the Alice support of $\phi_i$. Contracting the remote ideal factors, including Bob's flag, with a bounded dual vector extracts $|b^g,g\rangle\otimes Z_{p,g}$. The dual uses only a nonzero ideal Schmidt value or a fixed linear combination of their reciprocals. Pulling back Alice, $W_{p,g}(b)$ is consequently a bounded right multiple of the matrix of $\Omega$ to level $k$. But this matrix is exactly a bounded right multiple of the normalized child matrix, using Charlie's projection and the child normalization. This proves (3) without a lower bound on **any** physical Schmidt value. All parent matrices together cover the physical input exactly by summing over the Charlie outcomes with the actual normalization factors.

Repeat with every site as centre and use Sections 3–4. At most four levels are lost beyond $k$, so level $8n$ suffices. All child calls decrease the number of parties. The projections needed for the comparisons and probes can be added with distinct input labels, keeping each common label identical wherever used. In a smaller support extend by the outside outcome as in Section 2. No conditional choice of an input during a run is needed. The whole finite table supplies all the marginal and joint experiments. All isometries are built from local settings and fixed target choices, with no action on the reference, so the statement holds for every purification.

In particular $\epsilon=0$ gives the requested orthogonal residuals on absorbing the flags into the junk. The power bound permits arbitrarily many small physical Schmidt coefficients, but no target-independent sample complexity follows.
