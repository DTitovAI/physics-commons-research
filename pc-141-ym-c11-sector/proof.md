# Conditional curvature and electric sectors for the four-dimensional SU(3) plaquette

## 1. Statement

This is a partial result for [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11). For every integer $L\ge 5$, put independent Haar probability on the positive links of the periodic $L^4$ lattice, with inverse matrices on reversed links. Weight this product by $Z^{-1}\exp(2S)$, where $S=\sum_p X_p$ with one copy of each unoriented elementary face. Use the defining representation and write
$$
 X_p+iY_p=\operatorname{Tr}U_p,\qquad x_p=X_p/3,\qquad y_p=Y_p/3,\qquad u=E x_p,\qquad v=E x_p^2.
$$
Translations and signed coordinate permutations make $u,v$ independent of the plaquette. The coupling is $b=2$, or $\beta_W=6$. We obtain
$$
 \boxed{0.4468 < u < 0.685}.
$$
The closed interval applies to every subsequential periodic limit by bounded continuity of the local observable. The proof includes odd sides. No assumption of a unique limit enters. All terminating decimals in inequalities and certificate parameters are rational numbers.

This improves both endpoints of [submission 4309](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309), whose [argument](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md) used unconditional scores and a single spatial vacuum projection. We reuse its frame geometry and transfer representation. Here a conditional estimate controls the shape of the entire plaquette law. For the opposite bound we retain a second set of spatial columns, the overlap of loop projections around a link, and the loss in the adjacent-slice second moment. The resulting width is 0.2382. The requested 0.001 and the continuum mass gap remain open. The exact checks are described in the [verification guide](README.md).

## 2. A conditional contraction for a path

Use the real metric $-\operatorname{Tr}(HJ)$ on traceless anti-Hermitian matrices. In an orthonormal basis $H_a$ one has $\sum H_a^2=-(8/3)I$ by conjugation invariance and the trace. Any link orientation can be used as its Haar variable.

Fix any set of link matrices and integrate the remaining ones with the normalized conditional Wilson density. Suppose that $k$ links of an oriented face with based product $Q$ are free. For any unit $H$, let each such link $e$ be varied by
$$
 U_e(t)=A_e^{-1}\exp(tH/k)A_e U_e
$$
with $A_e$ the original prefix of the oriented face from its base to that link. Prefixes are triangular in path order, so successive left translations preserve product Haar measure. Each prefix changes by left multiplication with an exponential of a multiple of $H$. Thus the transported generator is constant along this flow, whose derivative we denote by $D_H$. We have $Q(t)=\exp(tH)Q$.

Write $m=\|E Q\|_{\rm op}$ in the conditional law, and $\ell_H=2D_H S$. Integration by parts gives $E\ell_H=0$ and
$$
 E\ell_H^2=-2E D_H^2 S\le 2(m+5g/k). \tag{1}
$$
Initially take $g=1$. The face itself contributes at most $m$ before the factor 2, because $-H^2$ is positive of trace one. Each of the other $5k$ faces meets only one altered link and contributes at most $1/k^2$. Distinct elementary faces meet in at most one link. More generally $g$ can bound the average of the absolute expected contributions from these faces in units of $1/k^2$.

Take a unit vector $w$ with $\|\mu\|=m$, $\mu=E Qw$. For $\ell_a=\ell_{H_a}$ one has $E[(Qw-\mu)\ell_a]=-H_a\mu$. The covariance matrix of the real scores is bounded by $2(m+5g/k) I$ by (1) in every direction. The map sending a scalar square-integrable function to its correlations with the scores therefore has squared norm at most this constant. Apply it componentwise, including real and imaginary parts, to get
$$
 \tfrac83 m^2 \le 2(m+5g/k)(1-m^2). \tag{2}
$$
The ratio $m^2/[(m+5g/k)(1-m^2)]$ increases for $0<m<1$. For $k=2,3,4$ this gives bounds $0.846,0.807,0.777$, respectively. The same bounds apply to the product along a free consecutive arc when all other links of its face are pinned, since the missing factors are unitary constants. Extra free links can be conditioned and then averaged.

Now pin just the four links of a face $p$. Each face $q$ attached along a link of $p$ has three free links. In (1) for $q$, condition additionally on $q$ to estimate each of its 15 other incident terms. The inserted conjugate of $-H^2$ is then fixed. Among these 15 faces at most two contain a link of $p$. They have at least two free links and the others have three. Indeed an extra contact can only occur by turning onto a side of $p$ from an endpoint of the shared link when the planes differ. Hence take $g=(2\cdot0.846+13\cdot0.807)/15$ in (2), giving
$$
 \|E[Q\mid\text{four links of }p]\|_{\rm op}\le 0.785 . \tag{3}
$$
This holds for any base and orientation of $q$. [Bounds](bounds.py) checks all four rational comparisons.

## 3. Geometry of the conditional density

Relative to Haar probability the marginal density of $P=U_p$ has the form
$$
 \rho(P)=e^{2X_p} L_0(P).
$$
Indeed integrating the other links with the central weight removed, and dividing by $Z$, gives the same result for any fixed tuple of four links of product $P$. Gauge changes at the other three vertices reduce every such tuple to three identities and its product. The remaining gauge change at the base makes $L_0$ central. Reflection of the face gives invariance under inversion. The integral is strictly positive and smooth.

We prove, for every unit $H$,
$$
 \left.\frac{d^2}{dt^2}\log L_0(e^{tH}P)\right|_{0} \ge -2\eta,\qquad \eta=0.828 . \tag{4}
$$
Use the variation of §2 on the four sides of $p$, with weight $1/4$ per side. Take $p$ in the first two coordinate directions. Vary also the following two families by left translations with transported generator as in §2.

* For each side, take the three-link detour from its tail to its head around the exterior coplanar square. Each of these twelve links has weight $a=0.029$. Its frame follows the central prefix to that side, then the detour prefix.
* Translate each side by each of $\pm e_3,\pm e_4$. These sixteen links have weight $b'=0.027$. Each frame follows the central prefix, then the transverse connector to the translated tail. The connectors are unchanged.

For each pinned tuple the change of free variables preserves Haar measure by triangularity. Differentiating the logarithm of the resulting integral gives twice the expected second derivative of $S-X_p$ plus four times the variance of its first derivative. We bound the negative of the expected second derivative from above.

On an attached face the two paths with common endpoints have the same initial frame. In that frame the direct path acquires $e^{tH/4}$ and the detour acquires $e^{3atH}$ or $e^{b'tH}$. Cyclicity puts the difference of the two exponents in the trace of the path quotient. The base conjugation is fixed by the pinned tuple. By (3) the contribution is at most $0.785$ times the square of the difference of the weights.

On every remaining affected face, all frame paths for its differentiated links avoid the entire face. To see this, two sides on one detour can only meet on its attached face. A translated side and its transverse connector can only meet on its attached face. No remaining face meets a central side. The remaining diagonals have 60 detour and 80 translated occurrences, five per link. There are four unordered pairs of detour links at the four corners, and six unordered pairs per translated square, with no pairs between the two families. The [enumeration](incidence.py) generates all these faces and checks frame disjointness. The selected vertices span at most three units per coordinate. For $L\ge5$ neither a new coincidence nor a new unit separation of selected vertices occurs on reduction modulo $L$. The contact check in §2 only uses links of $p$ and $q$ in this same local geometry.

For a diagonal term, condition on the frame and leave the four links of that face free. The resulting bound in units of the squared weight is 0.777. For a mixed term the two generator insertions split a cyclic word of four links into two arcs, possibly with one empty. There are always two consecutive links in one arc. Keep these two free and pin the rest, including the frames. By §2 the averaged two-link product has norm at most 0.846. The trace norm of the complementary product with two generator insertions is at most one by Hilbert–Schmidt Cauchy–Schwarz. This argument permits either orientation of the links and does not assume independence within the arc. The total is bounded by
$$
 0.785[4(1/4-3a)^2+16(1/4-b')^2]
 +0.777[60a^2+80(b')^2]+0.846[8a^2+48(b')^2]
 =0.82784008<\eta .
$$
This proves (4).

## 4. Stochastic comparison and an outward-rounded integral

Take eigenangles $(r-s,2s,-r-s)$ on the traceless plane. Ordering the three angles with spread at most $2\pi$ gives $0\le r\le\pi$, $|s|\le r/3$. Inversion and a permutation permit folding to $s\ge0$. The Weyl integration formula gives the density, up to a positive constant,
$$
 J=\sin^2 r\,(\cos 3s-\cos r)^2,\qquad X=2\cos r\cos s+\cos 2s .
$$
Indeed the three half-difference sines have arguments $r,(r-3s)/2,(r+3s)/2$. Let $\nu$ be the reference law on this folded domain with density proportional to
$$
 J\exp(2X-\eta(2r^2+6s^2)).
$$
By (4) the function $\log L_0+\eta(2r^2+6s^2)$ is convex on the entire plane, since a traceless diagonal increment has squared norm $2(dr)^2+6(ds)^2$. It is separately even in both coordinates by permutation and inversion. Therefore the likelihood ratio of the true folded law to $\nu$ is increasing in both coordinates, in the weak sense.

Under $\nu$ increasing functions are positively correlated. On the interior the mixed derivative of the log density is
$$
 4\sin r\sin s +\frac{6\sin r\sin 3s}{(\cos 3s-\cos r)^2}\ge0.
$$
Thus for increasing $r$ the conditional density of $s$ changes by an increasing likelihood ratio on the overlap, with any new support to the right. The difference of the two normalized densities changes sign at most once, from negative to positive. Hence the conditional expectation of every increasing function of both coordinates increases with $r$. Apply the one-variable covariance inequality first within each conditional law and then to these conditional means. That inequality follows by integrating the product of differences over two independent copies.

This proves the comparison for every bounded increasing function on the folded domain. Both partial derivatives of $X$ are nonpositive, since $\cos r+2\cos s\ge0$. Consequently
$$
 u\le E_\nu X/3 < 0.685. \tag{5}
$$
Here is the sign certificate for the strict inequality. Put $r=\pi t$, $s=r h/3$ for $(t,h)\in[0,1]^2$ and define
$$
 F(t,h)=t\,J\,(X/3-0.685)\exp(2X-6-\eta(2r^2+6s^2)).
$$
The Jacobian apart from $t$ and the exponential shift give a positive constant. The integral of $F$ is less than $-6\cdot10^{-9}$ by [integral.py](integral.py).

For details, in either variable separately allow a complex disk of radius $1/8$ about any real point in the unit interval, keeping the other variable real. The imaginary parts of $r$ and $3s$ have size below 0.4. The relevant trigonometric functions have modulus at most $\cosh(0.4)<1.1$, so $|X|\le3.52$. The exponent has real part at most $2(3.52)-6+(8/3)0.4^2<1.5$. With $|t|\le9/8$ this gives $|F|<100$. Cauchy's estimate bounds the normalized sixteenth derivative by $100\cdot 8^{16}$. On each of 26 equal panels, integrate the degree-15 interpolant on the symmetric rational nodes in the script. The product of the distances to each pair of symmetric nodes is at most the squared half-width. Thus by the interpolation remainder the one-axis error is at most $100(4/26)^{16}$ on the whole interval. All weights are verified positive with total one. The tensor error is at most twice the one-axis bound.

The script brackets $\pi$ by the alternating series in Machin's identity and uses integer intervals scaled by $10^{26}$ with outward rounding. It evaluates cosine through degree 52 and $e^{-z/64}$ through degree 26 for $0\le z/64\le1$, then squares six times. The Taylor errors before squaring are below one grid unit, using the degree-53 cosine expansion with its zero odd term. At $t=0$ and $h=1$ the integrand vanishes. This proves the sign using rational operations only.

A diagnostic from [§6 of the previous work](https://github.com/DTitovAI/physics-commons-research/blob/41d8d4b0aebd4da886b693c599a63ddd8a18ab7f/pc-141-ym-c11/plaquette.md) is the surrogate density proportional to $e^{4X}$. It passed the earlier reduced scalar tests. Its environment log density has curvature $-2$ at the identity in every unit direction, violating (4). It also cannot be the weak limit of the true one-face laws. Its ratio to $\nu$ decreases strictly in both coordinates in a sufficiently small positive interior region, as follows by differentiating $2X+\eta(2r^2+6s^2)$. Take two small interior boxes there, strictly ordered in both coordinates. For true laws their masses divided by the respective reference masses must be in increasing order. The inequalities pass to this putative limit because the box boundaries are null for that density. This rules out a distribution, without ruling out its mean for a different distribution.

## 5. Temporal sector constraints

Choose the fourth axis as time. On a spatial slice use the product Haar Hilbert space of link variables. Let $K$ be the tensor product of one-link Haar convolutions with $k=\exp(2X)$, $W$ multiplication by the product of spatial plaquette weights, and $P_g$ the Haar average over independent site gauge changes. Simultaneous gauge changes on the two slices preserve each convolution kernel by centrality. Thus $P_g$ commutes with $W,K$. Set
$$
 T=W^{1/2}P_g K W^{1/2},\qquad H=W^{1/2}T^{L-1}W^{1/2}.
$$
In the periodic trace $\operatorname{Tr}T^L$ the site integrations are precisely integrations over temporal links. The adjacent multiplication factors give one entire spatial weight per slice. A central insertion on one timelike face replaces the corresponding factor of $K$ by convolution with the inserted weight. The projection can be dropped at this cut because $P_g H=H=H P_g$. This also works for spatial gauge-invariant multiplication insertions on either end of the cut.

Here are the positivity and normalization details. For an irreducible $R=(p,q)$ let $m_{Rj}$ count its copies in $(3\oplus\bar3)^{\otimes j}$. Put
$$
 a_R=\sum_{j\ge0}\frac{m_{Rj}}{j!},\quad
 b_R=\sum_{j\ge0}\frac{j m_{Rj}}{6j!},\quad
 c_R=\sum_{j\ge0}\frac{j(j-1)m_{Rj}}{36j!}.
$$
These are the character coefficients for $k,xk,x^2 k$, since $6x=\chi_3+\chi_{\bar3}$. With Haar probability, convolution has eigenvalue equal to the character coefficient divided by dimension. All $a_R$ are positive, and all three series converge absolutely when weighted by dimensions by evaluation at the identity. Thus $K$ and $T$ are positive trace class and $H$ is positive for either parity. This is all the transfer positivity used in the proof.

Let $Z=\operatorname{Tr}(HK)$ and $\rho_e=K^{1/2}HK^{1/2}/Z$ on the full spatial slice. The diagonal probabilities of the irreducible labels on one link under $\rho_e$ are denoted by $\pi_R$. They obey
$$
 u=\sum_R \pi_R b_R/a_R,\qquad v=\sum_R \pi_R c_R/a_R,\qquad
 \pi_R/a_R\le\dim(R)/a_0 . \tag{6}
$$
The last bound follows by inserting $\chi_R e^{-2X}$ on a temporal plaquette. This gives $\pi_R/a_R$ by the same convolution argument, with harmless conjugation of the label under the opposite orientation. Its absolute value is at most $\dim(R) E e^{-2X}=\dim(R)\pi_0/a_0$. Label probabilities agree under spatial symmetries with orientations adjusted as needed.

Call $3,\bar3$ fundamental labels and call all labels with $p+q\ge2$ higher labels. Write $s$ for the probability of a nontrivial link and $h$ for the probability of a higher label. Here and below these letters denote sector probabilities, independent of the integration parameters in §4. Define
$$
 d=0.42253,\quad \delta=0.15355,\quad \delta_H=0.1448,\quad
 e=u-d-\delta s-\delta_H h.
$$
Then
$$
 e\ge0,\qquad v\le 0.2435+0.112s+0.2h+6e. \tag{7}
$$

For replication, let $y_R=d+\delta 1_{p+q>0}+\delta_H 1_{p+q\ge2}$ and $v_R^*=0.24349+0.112\,1_{p+q>0}+0.2\,1_{p+q\ge2}$. A superscript $*$ on $a,b,c$ means truncation through power 32. For $p+q\le4$ the script checks
$$
 b_R^*\ge y_R(a_R^*+\epsilon),\qquad
 c_R^*\le v_R^* a_R^*+6(b_R^*-y_R a_R^*),
 \qquad \epsilon=\frac{6^{33}}{33!}\frac{34}{28}.
$$
It uses the six increments $(1,0),(-1,1),(0,-1),(0,1),(1,-1),(-1,0)$ in the tensor product with $3\oplus\bar3$, omitting negative coordinates. In particular $j\ge p+q$. For higher levels the two required comparisons follow termwise for $j\ge5$ in the first bound and $5\le j\le32$ in the second. In the second inequality one may replace the right side by its full series since each added term is nonnegative. By (6) the omitted $c_R$ terms contribute in aggregate at most
$$
 a_0^{-1}\sum_{j\ge33}\frac{j(j-1)6^j}{36 j!}
 \le \frac{6^{31}}{31!}\frac{32}{26}<0.00001 ,
$$
where $a_0\ge1$. This proves (7). Also, writing $\lambda_R=a_R/(\dim(R)a_0)$, the same denominator tail gives
$$
 \lambda=\lambda_3=\lambda_{\bar3}\ge d,\qquad
 \lambda_6=\lambda_{\bar6}>0.1359,\qquad \lambda_8>0.1622. \tag{8}
$$

## 6. Loss between adjacent spatial slices

Let $f=x_p$ on a spatial plaquette and $f'$ its translate by one time step. Put $C=E[ff']$. We derive an upper bound strictly useful beyond $C\le v$ in the range of interest.

Let $D_i$ be the frame derivative from §2 on all four links of $p$ with weight $1/4$, for generator $H_i$. On functions of the product $P$ this acts as differentiation in $e^{tH_i}P$. Put $g_i=D_i f$, $G=\sum_i g_i^2$, $\Delta=\sum_i D_i^2$ on such functions. The following identities use $x=X/3$ and $y=Y/3$ on this plaquette.
$$
 \Delta f=-\tfrac83 f,\quad G=\tfrac16+x/3-x^2/2+y^2/6,\quad
 \Delta G=-\tfrac19-\tfrac43 x+\tfrac{29}{9}x^2-\tfrac{11}{9}y^2. \tag{9}
$$
The first formula follows from the Casimir. For the second, diagonalize $P$ and project the angle derivative of $\operatorname{ReTr}P/3$ onto the traceless plane. Use $\operatorname{Tr}(P^2)=(X+iY)^2-2(X-iY)$. The same computation for $y$ gives $\|\nabla y\|^2=1/6-x/3+x^2/6-y^2/2$. Using $\Delta y=-8y/3$ and the product rule gives the third formula. In particular the coefficient on $y^2$ is $-1/6-8/9-1/6=-11/9$. An [alternative calculation](radial.py) takes the radial Laplacian in two angles with the Weyl weight and verifies (9) coefficient by coefficient.

Consider the weighted divergence
$$
 B=\Delta f+2\sum_i g_iD_i S,\qquad E[B\psi]=-E\sum_i g_iD_i\psi.
$$
The second identity holds for any smooth function of the whole lattice by the divergence-free property of the $D_i$. Consequently
$$
 E B^2=\tfrac83 E G+\tfrac12 E\Delta G
             -2E\sum_{i,j}g_i g_j D_jD_i S . \tag{10}
$$
Indeed the terms differentiating $g_i$ use $\sum_j g_j D_j g_i=D_iG/2$. The commutator correction vanishes since on functions of $P$ the structure constants in an orthonormal basis for the invariant metric are antisymmetric in the two indices contracted against the gradient. Integrate $-\sum_i E[(D_iG) D_i S]$ by parts once more.

In the last term of (10) we can evaluate the second derivative with the coefficients $g_i$ frozen at the starting point. Its direction is $\sum_i g_i H_i$ of squared norm $G$. The face itself contributes at most $G$ to the negative second derivative. Each of 20 attached faces contributes at most $0.785\,G/16$ in conditional expectation by (3). For the translated divergence $B'$ we also have
$$
 |E[BB']|\le \tfrac12 E G.
$$
In fact the frames and coefficients of the two plaquettes depend on disjoint links. Only four timelike faces contain one link of each, and the mixed trace on each is bounded by $\sqrt{GG'}/16$ by the Hilbert–Schmidt inequality. The factor 2 is from the action, and $E\sqrt{GG'}\le EG$.

Now $E[(B-B')(f-f')]=-2EG$. For $l=0.13$, expand the square of $f-f'+l(B-B')$ and divide by two. This gives
$$
 C\le v-(2l-l^2 k_*)EG+\tfrac12 l^2 E\Delta G,\qquad
 k_*=\tfrac83+2+\tfrac52\cdot0.785+\tfrac12.
$$
With $g_*=2l-l^2 k_*>0$ we may discard both nonpositive contributions proportional to $E y^2$. Thus
$$
 C\le Dv+E_0+F_0u,\quad
 D=1+g_*/2+29l^2/18,\quad E_0=-g_*/6-l^2/18,\quad F_0=-g_*/3-2l^2/3. \tag{11}
$$

## 7. Two groups of spatial columns

Let $O$ multiply by $x_p$ on a spatial plaquette. Use Hilbert–Schmidt vectors
$$
 J_0=H^{1/2}K^{1/2}/\sqrt Z,\qquad J_1=H^{1/2} O K^{1/2}/\sqrt Z.
$$
By the trace description in §5,
$\|J_0\|^2=1$, $\operatorname{Re}\langle J_0,J_1\rangle=u$, and $\|J_1\|^2=C$. In particular $C$ is nonnegative. Moreover $J_0^*J_0=\rho_e$. Take all local projections below on the four links of $p$, tensored with identity on the other links of the slice.

Write $N$ for the number of nontrivial labels on these four links, $N_H$ for the number of higher labels, $P_0$ for $N=0$, $P_1$ for $N=1$ with its unique nontrivial label fundamental. Let $p_j=\Pr(N=j)$ under $\rho_e$, $r=p_4$, and $\Pi$ the rank-one local projection onto the normalized function
$$
 \Omega=(\chi_3(U_p)+\chi_{\bar3}(U_p))/\sqrt2 .
$$
It lies in $N=4$ with fundamental labels. Denote its probability by $w=\operatorname{Tr}(\rho_e\Pi)$. Use $h_1=\Pr(N=N_H=1)$ and $h_4=E_{\rho_e}[N_H\,1_{N=4}]$. We have
$$
 \sum_j j p_j=4s,\qquad h_1+h_4\le 4h.
$$

**Vacuum column.** Normalize the local four-link convolution by dividing by $a_0^4$ and call it $K_p$. It has eigenvalues $\prod_e\lambda_{R_e}$. Since $O1=\Omega/\sqrt{18}$,
$$
 K_p^{-1/2} O K_p P_0 O K_p^{-1/2}=\frac{\Pi}{18\lambda^4}.
$$
Here and in the next column calculation the inverse acts only on explicitly finite Peter–Weyl subspaces. Equivalently one can sandwich the bounded identity or inequality by $K_p^{1/2}$, tensor with the remaining convolution and trace against $H/Z$ with the normalization restored. This gives
$$
 \|J_1 P_0\|^2\le M w,\qquad M=1.745. \tag{12}
$$

**One fundamental link.** The next estimate is
$$
 \|J_1 P_1\|^2\le 0.68 p_3+(r-w)+0.91 h_4. \tag{13}
$$
To prove it consider the local map $A=K_p^{-1/2} O K_p^{1/2}P_1$. Its image is orthogonal to $\Omega$ since a single fundamental link transforms nontrivially under independent gauge transformations at its endpoints, whereas $\Omega$ is invariant. The map commutes with these transformations. The eight input spaces (one of four edges and one of two labels) are inequivalent irreducible representations of the product of gauge groups at the four vertices. Each is a fundamental times its dual at the two endpoints, with trivial action at the remaining vertices. Thus after any gauge-equivariant weighting of the output, their images are mutually orthogonal and the squared norm on each input is a scalar by Schur's lemma.

Choose the input edge first in the path, orient it in the forward direction, and consider an input in label $3$. The other three edges acquire fundamental labels after multiplication by $O$. On the input edge the two terms of $O$ give $3\otimes3=6\oplus\bar3$ and $3\otimes\bar3=1\oplus8$. For a unit input the squared norm before convolution factors in a component $T$ is $\dim(T)/324$. To verify this, average over the nine orthonormal input matrix coefficients $\sqrt3 U_{ab}$. For one trace term write $\operatorname{Tr}(U V)=\sum_{cd} U_{cd}V_{dc}$ with $V$ the product on the other three links. Integration over $V$ supplies the factor $1/3$ from matrix coefficient orthogonality, canceling the input factor 3. The sum over $a,b,c,d$ after projecting the tensor-product matrix to $T$ is its squared Hilbert–Schmidt norm $\dim(T)$. Divide by nine and by $6^2$. The conjugate trace has the same calculation, and its other-link labels are orthogonal to those of the first term. Conjugating the input interchanges the two decompositions up to duality. The factor in the squared norm from $K_p$ is $\lambda/(\lambda^3\lambda_T)$.

Consequently $AA^*\le R$ where
$$
 R=0.68\,1_{N=3}+(1_{N=4}-\Pi)+0.91 N_H\,1_{N=4}.
$$
Indeed the range is in the support of $R$. The squared norm of $R^{-1/2} A$ there is at most
$$
 \frac{1}{324d^2}\left[
 \frac{1}{0.68}+\frac{3}{d}
       +\frac{6/0.1359+8/0.1622}{1.91}\right]<1.
$$
The [colour-projector check](color.py) computes the four partial traces separately. The four contributions correspond to $T=1,\bar3,6,8$ or their duals. This proves (13) by the sandwich and trace operation described above.

## 8. Sharing one spatial link

For a fixed spatial edge there are four incident spatial plaquettes. Their four link sets are pairwise disjoint away from that edge. On any one link the reduced density of the unit vector $\Omega$ is the identity on an 18-dimensional subspace divided by 18. Indeed the two characters use orthogonal labels on the link and its complement. Each has a Schmidt expansion with nine equal coefficients $1/3$, by matrix element orthogonality applied to the link and the product of the other links. Reversing orientation preserves the full 18-dimensional space.

For two such plaquettes $p,q$ the product of the extended projections has norm $1/18$. In the two Schmidt expansions, contraction on the common link gives $1/18$ times the unitary change of basis between its two Schmidt bases, acting between the complementary Schmidt spaces, with zero on their orthogonal complements. This calculation also works with all other links carried along as spectators.

Split by the commuting indicators of nontriviality on the union of the incident plaquettes. They commute with each loop projection. In a block with the central edge active and $j\ge1$ fully active plaquettes only $j$ projections can contribute. Their sum has norm at most $1+(j-1)/18$. For example, the operator summing the $j$ inclusions of their ranges has Gram matrix with identity diagonal and off-diagonal blocks of norm at most $1/18$. With $j=0$ the sum vanishes. Averaging even the relaxed bound $17/18+j/18$ on the active-edge blocks gives
$$
 4w\le(17/18)s+4r/18,\qquad w\le s/4+(r-w)/17. \tag{14}
$$
The same $w$ applies to each orientation since $\Omega$ is real and symmetric under reversing the loop. No product assumption on the sector probabilities enters.

## 9. Combining the lower certificate

Apply $2\operatorname{Re}\langle j,k\rangle\le q\|j\|^2+\|k\|^2/q$ to the right projections of $J_0,J_1$ onto $P_0,P_1,I-P_0-P_1$, respectively, with
$$
 a=0.32,\qquad b'=0.67,\qquad c=1.02,\qquad
 t=b'-a=c-b',\qquad \xi=1/b'-1/c.
$$
The part from $J_0$ is $a+4ts+t h_1-t p_3-2tr$ by counting. The part from $J_1$ is at most
$$
 C/c+(1/a-1/c)M w+\xi[0.68p_3+(r-w)+0.91h_4]
$$
by (12) and (13). Set $\theta=(1/a-1/c)M-2t>0$. The sum of terms containing the two loop probabilities is $\theta w+(\xi-2t)(r-w)$. Apply (14) and use $0.68\xi\le t$ and $\xi+\theta/17\le 2t$. This yields
$$
 2u\le a+A s+B_* h+C/c,\qquad
 A=4t+\theta/4,\qquad B_*=4\max(t,0.91\xi). \tag{15}
$$
By (7) and (11) the respective coefficients on $s,h,e$ in the resulting right side are $A+0.112D/c$, $B_*+0.2D/c$ and $6D/c$. They are bounded by $14.86$ times $\delta,\delta_H,1$ respectively, all variables being nonnegative. Hence
$$
 2u\le a+\frac{E_0+F_0u+0.2435D}{c}+14.86(u-d).
$$
Left minus right is strictly decreasing and strictly positive at $u=0.4468$. This proves the lower endpoint. The sign is negative at $0.447$, so rounding the endpoint up to that value would require another estimate. The constants in this elimination and all scalar inequalities in §§5–9 are checked in [bounds.py](bounds.py).

## 10. Scope of the certificates

The upper argument provides a comparison measure and a signed integral bound. The lower argument uses nonnegative local operators, a square of a weighted divergence and explicit scalar multipliers. Neither uses feasibility inferred from a floating-point solver or a reflection block extrapolated from even lattices. The checks concern arithmetic and finite incidence, with the analytic arguments left for mathematical review. The estimates do not certify the width requested by YM-C11. The next obstruction is the cost of the complement of the vacuum and single-fundamental columns in (15). Resolving it would require information on correlations of the remaining electric sectors.
