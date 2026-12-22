# Alternating variance metrics for PEPS belief propagation with entangled links

**Partial answer to [PC-90200](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90200).** We give a sufficient condition for uniqueness on every graph of maximum degree four in a factorized class. The core Gram ratios may approach five. The link condition allows entangled operators with a negative partial transpose. The theorem concerns the original fixed bases and normalized equations. It gives no global iteration theorem and leaves unrestricted Gram matrices open.

## 1. Factorization criterion

At each incidence $(v,e)$ choose a finite core leg of dimension $d_{v,e}$ and a unital completely positive map $\Lambda_{v,e}$ from its matrix algebra to the physical edge matrix algebra of size $D_e$. Require $\Lambda_{v,e}^*(I)>0$, where star on a map denotes the trace adjoint. Suppose that in the given bases
$$
 G_v=\big(\bigotimes_{e\ni v}\Lambda_{v,e}\big)(H_v),\qquad
  I\preceq H_v\preceq k_v I,\qquad k_v<5.                     \tag{1}
$$
Positive scalar rescaling of $G_v$ is harmless. The *core* $H_v$ may be fully noncommuting. Its bound is an assumption on the factorization. It implies the corresponding spectral bound for $G_v$.

For the two endpoints $v,w$ of $e$ define
$$
 C_e=(\Lambda_{v,e}^*\otimes\Lambda_{w,e}^*)(|\Omega\rangle\langle\Omega|),
 \quad |\Omega\rangle=\sum_{j=1}^{D_e}|jj\rangle.
$$
These operators are positive semidefinite with positive definite marginals. Use $\Gamma$ for partial transpose on the second factor.

**Theorem.** The normalized fixed point of the problem exists and is unique if every $C_e$ is a finite sum of the following types, allowing nonnegative multiples and local congruences $C\mapsto(F\otimes J)C(F\otimes J)^\dagger$ (also rectangular).

* $C\succeq0$ with $\langle z|C^\Gamma|z\rangle\ge0$ for every vector of Schmidt rank at most two. This includes every operator with positive partial transpose.
* $C=I+P$ where $P\succeq0$ and $\langle x\otimes y|P|x\otimes y\rangle\le2$ for all unit product vectors.

In particular the second test allows $C=I+b|\Omega_d\rangle\langle\Omega_d|$ for $0\le b\le2$, using the unnormalized vector in dimension $d\ge2$. These links have negative partial transpose for $1<b\le2$. The number two is sharp for the all-filter inequality used below. It is not a claimed threshold for nonuniqueness.

We use the four-variable estimate and the fixed-point linearization of [Zhang and Cui, #2079](https://github.com/OpenRSI-Foundation/physics-commons/issues/2079) ([covariance](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/covariance.md), [Jacobian](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/jacobian.md)). The change is to keep distinct input and output costs on a bipartite expansion. Ordinary variance alone is too large to pay for itself under the linearized pairing. Its dual is a harmonic weight, exactly the one controlled at the inserted links.

## 2. Two local forms

For a positive definite density $\sigma$ with eigenvalues $s_j$ and Hermitian scores put
$$
 K_\sigma(X,Y)=\operatorname{Tr}\sqrt{\sigma}X\sqrt{\sigma}Y,\quad
 V_\sigma(X)=\operatorname{Tr}\sigma X^2,\quad
 D_\sigma(X)=\sum_{i,j}\frac{2s_i s_j}{s_i+s_j}|X_{ij}|^2.
$$
The squared norms $V$ and $D$ are dual under $K$ since the three entry weights are arithmetic, harmonic and geometric means. This remains true on $\operatorname{Tr}\sigma X=0$, the common orthogonal complement of the identity. Also
$$
 D_\sigma(X)=\min_{(L+L^\dagger)/2=X}\operatorname{Tr}\sigma L^\dagger L. \tag{2}
$$
Minimize $s_j|L_{ij}|^2+s_i|L_{ji}|^2$ at $L_{ij}+\overline{L_{ji}}=2X_{ij}$, and use real diagonal entries.

At a node with positive semidefinite operator $T$ and definite input rays $A_i$, write $R=\bigotimes_i A_i$, $Z=\operatorname{Tr}TR$, $\rho=\sqrt R T\sqrt R/Z$. The outgoing matrix $B_i$ is the ordinary partial contraction of $T$ against the other inputs, without transpose. We will have $B_i>0$. Then $\rho_i=\sqrt{A_i} B_i\sqrt{A_i}/Z$. Define
$$
 Q_\rho(X)=\sum_{i\ne j}\operatorname{Tr}\rho X_i X_j
$$
using operators on their own legs, with $\operatorname{Tr}\rho_i X_i=0$.

**Core estimate.** For $T=H_v$ and any nonzero such tuple,
$$
 |Q_\rho(X)|<\sum_i V_{\rho_i}(X_i).                               \tag{3}
$$
Measure the spectral projectors of the separate $X_i$. The joint law is a tilt of a product law with probabilities proportional to $\operatorname{Tr} A_i E_{i,x_i}$. Its weights are expectations of $H_v$ in products of the states $\sqrt{A_i}E_{i,x_i}\sqrt{A_i}/\operatorname{Tr} A_i E_{i,x_i}$, hence in $[1,k_v]$. The classical estimate in Section 6 gives the upper sign. The lower sign follows from strict positivity of the variance of the sum on the full product support. A constant sum would force all the centered functions to vanish.

**Link estimate.** For $T=C_e$ we have
$$
 |Q_\rho(X)|\le D_{\rho_1}(X_1)+D_{\rho_2}(X_2).                      \tag{4}
$$
This step is proved next and holds for arbitrary definite filters in the definition of $\rho$.

## 3. A positive test with non-Hermitian lifts

Write $\Re L=(L+L^\dagger)/2$. For arbitrary lifts $L,M$ on separate legs put
$$
 W=L^\dagger L\otimes I+I\otimes M^\dagger M-2\Re L\otimes\Re M .
$$
It suffices to show $\operatorname{Tr}\tau W\ge0$ for every locally filtered copy $\tau$ of an allowed generator. Add the inequalities, use (2) for the actual normalized marginals and replace $M$ by $-M$ for the other sign. This procedure does not require centering separately on the summands.

For the first generator, the rank-two condition is preserved by local congruence, as partial transpose just conjugates the second filter. Set $A=L\otimes I-I\otimes M$ and $B=L\otimes I-I\otimes\overline M$. Then
$$
 W=\tfrac12 A^\dagger A+\tfrac12(B^\dagger B)^\Gamma.
$$
Expand $B^\dagger B$ as the sum of outer products of $B^\dagger|ij\rangle$. Each such vector has Schmidt rank at most two, proving the claim.

For the second generator write $\tau=(F\otimes J)(I+P)(F\otimes J)^\dagger$. Scale the nonzero filters so $\operatorname{Tr}FF^\dagger=\operatorname{Tr}JJ^\dagger=1$. Subtract the same real constant from $L,M$ so their real means against $FF^\dagger,JJ^\dagger$ are opposite. This leaves $W$ unchanged. Set $a=\|LF\|_{\rm HS}^2$, $b=\|MJ\|_{\rm HS}^2$ for the shifted lifts. The filtered identity contributes at least $a+b$.

In the filtered $P$ term, $W$ is the sum of $\tfrac12 A^\dagger A$, half of $L^\dagger L\otimes I+I\otimes M^\dagger M$, and $-\Re(L\otimes M)$. Dropping the two positive terms leaves a possible loss bounded by
$$
 |\operatorname{Tr}P(F^\dagger L F\otimes J^\dagger M J)|
 \le2\|F^\dagger L F\|_1\|J^\dagger M J\|_1
 \le2\sqrt{ab}.
$$
Indeed Cauchy–Schwarz for $P$ bounds each matrix element between unit product vectors by two. Expand both factors in singular vectors and then use the Hilbert–Schmidt product bound for the trace norm. Since $2\sqrt{ab}\le a+b$, (4) follows.

**Limit of the test.** For $I+b|\Omega_2\rangle\langle\Omega_2|$ use $F=J=\operatorname{diag}(\sqrt{1-\epsilon},\sqrt\epsilon)$ and $L=M=|0\rangle\langle1|$. Direct substitution gives $\operatorname{Tr}\tau W=2\epsilon+2b\epsilon^2-b\epsilon(1-\epsilon)$. This is negative for $b>2$ and $0<\epsilon<(b-2)/(3b)$. The scores are centered since the marginals are diagonal. Minimization in (2) can only decrease the cost. The example also works by compression in larger dimension and by continuity with invertible filters. The tests permit more filters than a particular graph may realize.

## 4. Expansion and continuation

Insert one degree-two node $C_e$ between the two cores of each edge. In this bipartite system all contractions pass their outputs to the next node without transpose. The original transpose is already present since
$$
 \operatorname{Tr}C_e(Y_v\otimes Y_w)
 =\operatorname{Tr}\big[\Lambda_{v,e}(Y_v)\Lambda_{w,e}(Y_w)^{\mathsf T}\big].
$$
In particular the link sends a core output $Y_w$ to $\Lambda_{v,e}^*(\Lambda_{w,e}(Y_w)^{\mathsf T})$. Pulling the original inputs back by $\Lambda^*$ gives the core inputs, and sending a core output $Y_v$ onward as $\Lambda_{v,e}(Y_v)^{\mathsf T}$ recovers the original message. All these identities hold on rays. The two constructions are inverse on fixed points by (1) and the displayed contraction, including for noninvertible maps. Every fixed point is definite: the cores produce definite outputs, and the links send them to definite inputs by the marginal assumption. Unit trace then fixes all scales.

Here are the derivative details. Represent an incoming variation by $\dot A_i=\sqrt{A_i}X_i\sqrt{A_i}$ modulo scale with the centered representative above. In the polar decomposition $\sqrt{A_i}\sqrt{B_i}/\sqrt Z=\sqrt{\rho_i}U_i$, define $Y_i=U_i B_i^{-1/2}\dot B_i B_i^{-1/2}U_i^\dagger$. For any Hermitian $W_i$,
$$
 K_{\rho_i}(W_i,Y_i)=Z^{-1}\operatorname{Tr}\sqrt{A_i}W_i\sqrt{A_i}\dot B_i
  =\sum_{j\ne i}\operatorname{Tr}\rho W_i X_j .
$$
The second equality differentiates the partial contraction. Taking $W_i=I$ shows centering. At the adjacent node along this incidence the two incoming and outgoing rays are reversed, so its marginal is $U_i^\dagger\rho_i U_i$. The score passed on is $U_i^\dagger Y_i U_i$ up to scale normalization. Transport therefore preserves all three forms. This is the polar identification of #2079 in the expanded convention.

The right side summed over $i$ is a symmetric bilinear form with diagonal $Q_\rho$. By the finite-dimensional spectral theorem (3) bounds its operator norm in the direct sum of $V$ norms by some $\theta<1$ at each fixed point. Duality therefore bounds $\|Y\|_D\le\theta\|X\|_V$, using square roots of the summed costs. At links (4) gives $\|Y\|_V\le\|X\|_D$. Take the largest core factor in this finite graph. The square of the expanded derivative is a strict contraction in the product norm with $V$ on core inputs and $D$ on link inputs. In particular there is no eigenvalue one.

Continue $H_v(t)=(1-t)I+tH_v$ with all maps fixed. At zero the original map is constant. At every parameter the derivative of the expanded fixed-point residual is invertible by the same argument. The normalized original fixed points form a compact set over $[0,1]$ by continuity on trace-one positive semidefinite matrices and the uniform spectral bounds in (1). Their expanded representatives are continuous images of this set by the pullback and core contractions. Thus each expanded fiber is finite, and the implicit function theorem and compactness make its cardinality locally constant, with no solutions escaping the interior. The fixed-point count remains one.

## 5. Separation and sharpness

Orient $K_5$ cyclically so each vertex has two incoming and two outgoing edges (steps one and two modulo five). All legs have dimension three. At a head use the identity map. At a tail use
$$
 \Lambda(Y)=\operatorname{diag}\left((2Y_{01}+\operatorname{Tr}(Y_{01})I_2)/4,\ Y_{22}\right)
$$
where $Y_{01}$ here means the principal two-by-two block on indices $0,1$. This map is unital, completely positive, trace preserving and self-adjoint. The link is the direct sum on matching sectors of $(I_4+2|\Omega_2\rangle\langle\Omega_2|)/4$ and $|22\rangle\langle22|$, with zeros elsewhere. It is allowed and has negative partial transpose.

Order legs as two heads and two tails. On the heads take the Bell projector on $(|00\rangle+|11\rangle)/\sqrt2$, and on each tail the projector onto $|2\rangle$. Denote their tensor product by $P_0$. Use
$$
 H= I+3.8 P_0+0.001 R,\quad
 R=\sum_{i=1}^2[J_{h_i}+D_{t_i}+I+Z_{h_i}X_{t_i}].
$$
Here $J$ is the all-ones matrix, $D=\operatorname{diag}(0,1,2)$, and $X,Z$ are the Pauli matrices on indices $0,1$ extended by zero. Unwritten legs carry identities. We have $0\preceq R\preceq14 I$. The maps leave $P_0$ fixed. The ratio for the actual Gram matrix is at least $4.8/1.014>4.7$ and at most $4.814$. A head partial transpose has a negative eigenvalue by testing the antisymmetric vector on the heads and $|22\rangle$ on the tails. The perturbation is unchanged by that transpose. This excludes a bounded positive product-measurement representation as in #2079.

Tracing out one tail gives ratio at least $(3+3.8)/(3\cdot1.014)$, violating the sufficient sum in Theorem A of [Qian, #2273](https://github.com/OpenRSI-Foundation/physics-commons/issues/2273). For the compatible symmetries of that work, a one-leg tail marginal is diagonal with simple spectrum, from the $D$ term splitting the two low levels. The corresponding head marginal has all off-diagonal entries nonzero from $J$. A compatible unitary must therefore be diagonal at the tail and have scalar conjugate at the head. Only scalars remain, so the commutants are nonabelian. The example also exceeds the unrestricted $4.09670$ of [Zhang and Cui, #2378](https://github.com/OpenRSI-Foundation/physics-commons/issues/2378). Taking the main coefficient to four from below and the perturbation sufficiently small gives ratios approaching five.

The uniform core threshold cannot be raised for this class. Use dephasing at both ends and the diagonal constant-string example of #2079 on $K_5$. The links are separable. With weights $1+c$ on the two constant strings and one elsewhere the homogeneous bit probability solves $(1-2p)(1-cp(1-p))=0$, giving three solutions for $c>4$.

The unrestricted identity wire has Choi matrix $|\Omega\rangle\langle\Omega|$ and fails (4) with the filters in Section 3 for small $\epsilon$, deleting the identity term. We have no factorization theorem for arbitrary $G_v$ under the sole Gram-ratio assumption.

## 6. Verification of the classical input

The scalar lemma and the certificate strategy here are due to [Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/fb9c596438b2482c06d8aa18a34399dcbb4e3066/gram/covariance.md). We supply a separate implementation in [scalar.py](scalar.py) using direct polynomial evaluations and integer interpolation. This section specifies why the finite checks suffice.

For a product law tilted by weights in $[1,5]$ on $d\le4$ coordinates and functions $f_i$ on single coordinates, the difference $2\sum\operatorname{Var}(f_i)-\operatorname{Var}(\sum f_i)$ is nonnegative. To check this, vary one underlying marginal at a time. Any tilted mixture of its slices is realized by dividing the desired masses by the positive slice weights and renormalizing. Fix the tilted mean of the sum. The difference is concave on that slice simplex with one further equality, so a violation persists on at most two points per coordinate. Next vary the tilted mass $p$ of a single cell, keeping the other cells in fixed proportions. The difference divided by $1-p$ is affine in $p$ by the two-component variance identity. It suffices to check endpoint tables and positive product odds, omitting singleton coordinates. This last argument on the original finite table also gives strictness for a nonconstant collection at interior weights, since equality would propagate to the all-one table. A ratio strictly below five can be rescaled to interior weights.

For binary digits with covariance $C$, check $2\operatorname{diag}(C)-C\succeq0$. Proper principal minors follow by marginalization and induction. Write $Z=\sum_x w_x\prod_i t_i^{x_i}$ at odds $t_i$ and denote derivatives by subscripts. Multiplying the matrix by $Z^2$ and dividing row $i$ by $t_i$ gives diagonal $Z_i(Z-t_i Z_i)$ and off-diagonal $t_j(Z_i Z_j-Z Z_{ij})$. Its determinant has individual degree at most $r=2d-2$ since the variable is absent from its own row and degree at most two elsewhere. Our script evaluates on the grid $0,\ldots,r$ in each coordinate and interpolates by an exactly checked inverse Vandermonde matrix. Bit flips and permutations exhaust endpoint tables through their orbits.

For each variable use $t=x/(1+x)$ or $(1+x)/x$ and clear positive denominators. A nonnegative coefficient list suffices. In the square test, spending equal amounts at indices $i-v,i+v$ to cover twice that amount at $i$ extracts a multiple of $(x^{(i-v)/2}-x^{(i+v)/2})^2$. For any unresolved chart put $z=x/(1+x)$, viewing coefficients in the basis $z^i(1-z)^{r-i}$ after division by $(1+x)^r$. The two half-interval transforms are substitution of $z/2$ and $(1+z)/2$, multiplied by $2^r$, then re-expansion in this basis. Chart 385 first reverses coefficients in its first three $x$ coordinates, equivalent to reciprocating those variables with denominator clearing. At the remaining all-lower corners after eight bisections per coordinate, $x_i\le1/255$. The script checks that constant and linear terms in the chart polynomial are nonnegative, that the quadratic form exceeds $2000000\sum_i x_i^2$ away from zero by leading minors, and that the total absolute tail from negative terms after weighting degree $h$ by $255^{2-h}$ is below that coefficient. This proves the sign there. See [scalar.txt](scalar.txt) for the counts.
