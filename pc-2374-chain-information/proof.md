# Which operational theories admit chain-rule mutual information?

## 1. Statements and scope

Use bits. The data consist of the allowed systems, states, composition, marginal maps and available channels. Equivalent copies may be identified, and we take a set of labels. Information is real and finite at every cut. The requirements are symmetry, nonnegativity, the classical Shannon values, data processing on either side (DPI) and

\[
 I(A:BC)-I(A:C)=I(AC:B)-I(B:C).                         \tag{1}
\]

All cuts here are evaluated on the indicated state or its actual marginals. The question is [PC-2374](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2374), motivated by Pawłowski et al. [1]. References and the scope of the literature comparison are in [review.md](review.md).

* **General test.** Section 2 gives a necessary and sufficient cancellation criterion on the operational data, and two extremal prices for every cut. Their equality tests uniqueness. For locally tomographic finite-dimensional theories with ordinary classical control the test uses only finite cancellations, with no auxiliary bounds. This characterization can involve infinitely many tests. It makes no computability claim for arbitrary presentations.
* **Rigidity.** Sections 3–5 derive flag averaging and a concave entropy potential from (1). If a single system is polytopal and allows all binary effects, its polytope must be a simplex. In the locally tomographic polytopal class with these effects this is a classification, with uniqueness in the admissible case. It requires no transitivity of reversible dynamics, spectral axiom, assumed entropy formula or continuity of information.
* **Other cases.** Sections 6–7 prove uniqueness for full finite-dimensional complex quantum systems, exhibit a Bell-local theory without an assignment, and compute the entire interval of possible values on a specified state of a theory admitting multiple assignments.

The structural theorems use standard convex operational composition. In particular one can independently prepare systems, discard them, use finite classical flags and conditional preparations, switch identical wires under classical control and compose these operations. Classical branches average affinely, tests separate states, and a classical register with a system is described by a subnormalized list of states. Finite-dimensional state spaces are compact convex sets. The completely general test in Section 2 also works if the available operations are specified more sparingly.

## 2. A criterion using cancellation of finite lists

Introduce a token for each allowed bipartite state with its cut (identify the two orders) and a separate unit token $e$. Use the real vector space of finite lists with signed coefficients. The following lists may be added with any nonnegative multipliers.

1. Each single token, including $e$.
2. Input minus output for every allowed local processing of a cut.
3. Either sign of the four-term list obtained by moving (1) to the left.
4. Either sign of $s-I_{\rm Sh}(s)e$ for each fully classical cut $s$.

Call their conic hull $C$. Membership always refers to a finite combination. A sum that cancels all state tokens and leaves a negative number of units is an obstruction.

**Bounded version.** Suppose for every state token $s$ some $b_s e-s$ with $b_s$ finite belongs to $C$. Section 3 gives explicit derivations in the interior-product case. Then

\[
\begin{split}
 \text{existence}&\ \Longleftrightarrow\ -e\notin C,\\
 \ell_s&=\sup\{t:s-te\in C\},\qquad
 u_s=\inf\{t:te-s\in C\}.                                  \tag{2}
\end{split}
\]

When feasible, the attainable values on $s$ form exactly the closed interval $[\ell_s,u_s]$. For example a directly equivalent uniqueness test is whether for every $\epsilon>0$ finite lists bound the price of that token from both sides within $\epsilon$.

*Proof.* Evaluate tokens by any assignment and $e$ by 1 for necessity. Conversely give each token the compact interval $[0,b_s]$. Any finite subsystem of list inequalities, with $e=1$ and the relevant box constraints, is a finite linear feasibility problem. By Farkas' lemma infeasibility combines its inequalities to give $-e$, substituting the finite derivations of the bounds. Thus the closed constraints in the product of all intervals have the finite intersection property. Compactness gives a simultaneous assignment.

For sharpness, any real number $t$ strictly below the minimum attainable value makes the extra constraint $te-s\ge0$ infeasible. Compactness gives a finite witness. The coefficient of the new list in the Farkas certificate must be positive, so rearranging gives $s-(t+\delta)e\in C$ for some $\delta>0$. Apply the same argument to upper bounds. Compactness attains both ends and convex combinations fill the interval. No closure of $C$ was used.

**Arbitrary presentations.** For each schedule of positive integers $b_s$, add the lists $b_s e-s$, forming $C_b$. Keep precisely those schedules for which no finite cancellation produces $-e$. There is an assignment iff some schedule survives, and the attainable set is the union over surviving schedules of the intervals (2) computed with $C_b$. Indeed every assignment is covered by rounding up its finite values, and the bounded proof applies separately. One may use just one integer per pair of system types under the structural assumptions of Section 3. Uniqueness at $s$ means the union is a singleton.

Here is an equivalent test entirely without schedules. Let $K$ be the closure of $C$ for the locally convex topology generated by all norms $\sum_i c_i|x_i|$ with arbitrary positive integer weights on the tokens. Every linear functional is continuous (bound each coefficient by such a weight). Then existence is equivalent to $-e\notin K$, and in the feasible case (2) with $K$ gives the infimum and supremum, allowing unbounded ranges. Indeed, strict separation of a point outside the closed convex cone gives a functional nonnegative on $K$ and strictly negative at the point. For $-e$ this normalizes to an assignment. For any other proposed inequality outside $K$, if the separator vanishes on $e$, add a sufficiently small positive multiple of an existing assignment before normalizing. Hence precisely the elements of $K$ hold for all assignments. This is a dual characterization by operations and marginal incidence, with the more concrete finite witnesses above when bounds are available.

## 3. Classical flags and finite upper bounds

Products have zero information by preparation from independent classical registers. Write
$J(A:B|X)=I(A:BX)-I(A:X)$, symmetric by (1) and nonnegative by DPI. On a classical flag $X$ one can copy that flag on both sides, giving

\[
 J(A:B|X)= I(AX:BX)-H(X).                              \tag{3}
\]

Indeed subtract $I(X:BX)=H(X)$ and use (1) and redundancy of an extra copy on the same side. The equality to $H(X)$ follows by dropping $B$ and, conversely, by preparing it from the flag in the marginal. Thus switches controlled by the flag leave $J$ unchanged. Splitting a label randomly with the same conditional state leaves $J$ unchanged as well, by appending the refinement on the right or discarding it in each term of the definition.

If in each branch of $X$ the state factors as $\rho^x_{AB}\otimes\sigma^x_{CD}$, then

\[
 J(AC:BD|X)=J(A:B|X)+J(C:D|X).                         \tag{4}
\]

Telescope in the first slot to get $J(A:BD|X)+J(C:BD|AX)$. In the first term $D$ can be attached on the right from $X$. In the second, $I(C:BDAX)=I(C:DX)$ since $AB$ can be attached on the right from $X$, and $I(C:AX)=I(C:X)$. Each attachment has a reverse discard.

Fix a state $\rho$ and a product padding state $\pi$ on the same wires. Let $F(p)$ denote $J$ for a binary flag selecting $\rho$ with probability $p$ and $\pi$ otherwise. Take two slots and three branches with probabilities $p,q,1-p-q$. Put $\rho$ in just the first slot on the first branch, just the second on the second branch and pad everywhere else. By (4) the result is $F(p)+F(q)$. Switching both parties' slots on branch two gives $F(p+q)$, since the other slot is always the same product. Hence $F$ is additive on this interval, nonnegative and therefore monotone. Its rational values are $pI(\rho)$, and squeezing gives the same for real $p$. For any finite ensemble switch the active pair into its own slot for each label, padding the rest. Equation (4) now yields

\[
 J(A:B|X)=\sum_x p_x I(A:B)_{\rho_x}.                   \tag{5}
\]

In particular for rational probabilities (5) has a finite derivation using the original lists, without a limit.

Write $\chi_S(p;s_i)=I(X:S)$ for the ensemble on $S$. Preparation from a copy and the possibility of a decoding measurement give $0\le\chi_S\le H(p)$, with equality at the upper end for perfectly readable labels. For distinct states a separating measurement gives strictly positive $\chi$ on a binary ensemble of positive weights. Telescoping a two-stage classical label and using (5) gives the grouping rule

\[
 \chi_S(\text{refined})=\chi_S(\text{group means})+
             \sum_j p_j\chi_S(\text{within group }j).
\]

Applying (1) twice gives

\[
 I(A:B)_{\bar\rho}-\sum_i p_i I(A:B)_{\rho_i}
      =\chi_A+\chi_B-\chi_{AB}.                           \tag{6}
\]

Indeed $\chi_{AB}-\chi_B=I(A:BX)-I(A:B)$, and $I(A:BX)=\chi_A+J(A:B|X)$.

Take a relative interior state $\omega$ of the joint state space. By compactness and an interior ball, one integer $m\ge2$ works for every $\rho$ in $\omega=\rho/m+(1-1/m)\sigma$ with $\sigma$ allowed. Equation (6) gives
$I_\rho\le m(I_\omega+h_2(1/m))$, where $h_2$ is binary entropy. Thus a common integer ceiling exists per pair for any assignment. If $\omega$ is a product, its zero information has a finite derivation and the bound $m h_2(1/m)$ is derivable in $C$ for each cut by the rational case of (5). In a locally tomographic theory choose affine bases of local states and take the product of their uniform means. The basis products are affinely independent and span the joint affine space by local tomography and separating product tests. Their simplex contains this product in its relative interior. This proves the claimed applicability of the bounded criterion.

## 4. Entropy forced up to affine freedom

For each system there is a finite concave function $h_S$ satisfying

\[
 \chi_S(p;s_i)=h_S(\bar s)-\sum_i p_i h_S(s_i).             \tag{7}
\]

For clarity, regard a distribution $p$ as a formal finite sum of point masses. Merging repeated points has no effect by grouping. On the kernel of the mass and first-moment map define
$L(t(p-q))=t(\chi(q)-\chi(p))$ for $t>0$ and equal-mean probability lists. Every nonzero kernel element has this form by separating its positive and negative parts. If $t(p-q)=u(r-s)$, then $tp+us=tq+ur$. Normalizing these two identical lists and grouping by the two terms cancels the same information of group means, proving well-definition. The same grouping on $tp+ur$ and $tq+us$ proves additivity. Homogeneity follows by scaling and reversal. Extend this linear functional to all lists, for instance by fixing values on an affine basis. Taking $h_S(x)=L(\delta_x)$ proves (7). The only freedom is affine. A separating measurement gives strict concavity. No limiting hypothesis at the boundary was imposed.

By (6) and (7) the difference

\[
 I(A:B)-\{h_A(\rho_A)+h_B(\rho_B)-h_{AB}(\rho)\}           \tag{8}
\]

is affine on the joint state space. Its values on all products are known from zero information there. In a locally tomographic theory this determines the difference everywhere. On a perfectly readable binary segment $[b,u]$ we also have the exact law

\[
 h((1-p)b+pu)=(1-p)h(b)+p h(u)+h_2(p).                   \tag{9}
\]


## 5. The polytope theorem

Let $P$ be the state space of one system, a polytope, and suppose every affine $P\to[0,1]$ is an available binary effect. **Then existence forces $P$ to be a simplex.** We need only strict concavity and (9), not any assumption identifying $h$ with mixing entropy. Dimensions zero and one are immediate. Work in the affine hull and assume dimension at least two.

For each facet $F$ let $f$ be its nonnegative defining slack normalized to maximum 1. For a maximizer $u$ and every $b\in F$, (9) holds by the test $f$. Use homogeneous coordinates $X=M(1,x)$ with $M>0$, extend $f$ linearly to these coordinates, and write $U=(1,u)$. Define $H(X)=M h(x)$, $L(r)=r\log_2 r$ with $L(0)=0$, and $\Delta_s L(r)=L(r+s)-L(r)$. On the cone over $\mathrm{conv}(F,u)$,
\[
 H(X+sU)-H(X)=s h(u)+\Delta_s L(M)-\Delta_s L(f(X)),
 \qquad s>0.                                             \tag{10}
\]
Indeed the unnormalized masses in (9) are $f(X)$ at $u$ and $M-f(X)$ at the base. Only the first changes.

**There is exactly one maximizer per facet.** Suppose $u,v$ are distinct maximizers. The interiors of their pyramids over $F$ overlap. For example, at small positive $f=\delta$ the sections $(1-\delta)F+\delta u$ and $(1-\delta)F+\delta v$ overlap around translates of any relative interior point of $F$. Take $X$ with $M=1$ in the open overlap. Subtracting the two (10) formulae gives
$H(X+sU)-H(X+sV)=s(h(u)-h(v))$.
Repeat at $X'=X+s(U-V)$, still in the overlap for small $s$. Thus $X+sV,X+sU,X+2sU-sV$ are distinct, equally spaced at the same mass, with equal consecutive increments of $H$. This contradicts strict concavity.

**Adjacent facets.** Consider different facets $F,G$ with slacks $f,g$ and distinct maxima $u,v$. If their open pyramids overlap, compute $H(X+sU+tV)$ in two orders by (10) for sufficiently small $s,t>0$. The mass terms telescope. The remaining mixed differences obey
\[
 \Delta_s\Delta_{t f(V)} L(f(X))
   =\Delta_t\Delta_{s g(U)} L(g(X)).
\]
Divide by $st$ and let the steps decrease to zero. Only the explicit smooth logarithms are differentiated. We get
$f(V)/f(X)=g(U)/g(X)$ throughout the open overlap. Unless $f(V)=g(U)=0$, the two defining slacks would be proportional, which is impossible for different facets.

For adjacent facets this overlap always exists when the maxima differ. At a relative interior point of their common ridge only those two slacks vanish (a two-dimensional transverse section is a wedge). Perturb to nearby $x$ with $f(x)=g(x)=\delta>0$, possible by independence of the two facet normals. Uniqueness gives $g(u),f(v)<1$. The point $(x-\delta u)/(1-\delta)$ is in the relative interior of $F$, since its $g$ slack is strictly positive and all other slacks apart from $f$ stay positive. Interchanging the roles proves the second membership. Thus **adjacent facets with different maxima each contain the other's maximum**.

**Global incidence.** Fix a selected maximum $u$. The facets avoiding $u$ are connected by ridge adjacencies within this collection. To see this, translate an interior point to the origin and pass to the polar polytope. The vertices for incident facets are exactly the maximizing face of the linear objective given by $u$. From any vertex off that face descend along strictly decreasing edges to the minimizing face, whose graph is connected. A decreasing edge exists away from the minimum because incident edge directions generate the tangent cone. Connectivity of a face follows in the same way with a generic objective on that face. Duality sends polar edges to ridge adjacencies. Now propagate from a facet with maximum $u$. An adjacent facet avoiding $u$ must also have maximum $u$.

Consequently, if $u_1,\ldots,u_m$ are all the different selected maxima, each facet contains all but its own maximum. The selected vertices are affinely independent by evaluating one normalized slack per maximum. Their average $z$ lies in the relative interior of $P$ since every facet slack is positive there.

**No extra vertex.** Suppose $y$ were another vertex. For each $u_i$ some facet containing $y$ avoids $u_i$, since the intersection of the facets incident at $y$ is just $\{y\}$. Its slack separates $u_i$ perfectly from the convex hull of $y$ and all the other selected vertices. Successively split off each $u_i$ in (9). Shannon grouping gives
\[
 h((1-t)z+t y)=(1-t)h(z)+t h(y)+h_2(t).
\]
Here the same splitting at $t=0$ gives $h(z)=m^{-1}\sum_i h(u_i)+\log_2 m$. The right derivative at $0$ is infinite, whereas extending the line slightly in the opposite direction inside $P$ gives a finite upper bound on the forward slope by concavity. This is impossible. Thus $P$ is exactly the simplex on the selected vertices.

For locally tomographic composites of simplex systems with all binary effects, products of vertex-coordinate effects give nonnegative joint coordinates summing to one. Product preparations and convexity realize every joint distribution. The channels act by stochastic maps. Shannon information therefore works. Successive binary splitting forces (7) to use Shannon entropy up to affine terms on every such system, and (8) on a spanning family of products proves uniqueness. This also covers a locally tomographic polytopal theory with all binary effects on every system.


## 6. Full finite-dimensional quantum theory

Assume ordinary complex matrix systems, tensor products, classical registers and all quantum channels. Von Neumann mutual information is feasible by the usual entropy identity, subadditivity and quantum DPI (equivalently use dilation and strong subadditivity). To see that there is no other assignment, fix one dimension. For every unitary conjugation $T$, the difference $h(Tx)-h(x)$ is affine by (7) and reversible processing. It vanishes at $\tau=1/d$ times the identity. Write the difference as $\langle a_T,x-\tau\rangle$ in Hilbert–Schmidt coordinates on the real traceless Hermitian space.

A finite concave function on the interior has a nonempty compact set of supergradients at $\tau$ (supporting hyperplane, with bounded slopes by an interior ball). The isometry $g\mapsto T^* g-a_T$ preserves that set onto itself, by transforming the supporting inequality and using the inverse conjugation. It therefore fixes the center $g_0$ of the smallest enclosing Euclidean ball, unique by the parallelogram law. Subtract $\langle g_0,x-\tau\rangle$ from $h$. The resulting function is invariant on all states, including the boundary, by the affine identity above. In particular pure states all have the same value. An orthogonal spectral ensemble is perfectly readable. Equation (7) forces $h$ to be von Neumann entropy plus a constant in this normalization. Applying (8) and the spanning products proves the claim in each dimension. Hybrid classical registers embed as diagonal registers and admit a decoding channel inverse on the image, so DPI in both directions fixes their values as well.

## 7. Why the allowed measurements matter

**A failure with only local Bell correlations.** Take a square with vertices encoding two bits, minimal tensor products (convex mixtures of elementary product states), and coordinate readouts. One may allow all binary effects and take channels generated by preparations, measurements, wire operations and classical controls. In the usual information-causality communication game with only a classical message, the shared states are simulated by shared randomness and local response functions. Hence those correlations obey information causality. The following obstruction only needs the coordinate tests.

Encode independent fair bits $X,Y$ at a vertex of $B$. Both are recoverable separately. By (1) and DPI,
\[
 I(XY:B)=I(X:B)+I(XB:Y)-I(X:Y)\ge 2.
\]
But $P=X\oplus Y$ is independent of $B$ since both diagonal midpoints coincide. Relabeling and (1) give
$I(XY:B)=I(P:B)+I(PB:X)-I(P:X)\le 1$,
using the copy upper bound on a classical label. This is already a finite negative-unit certificate. The independence is operational, even though either bit alone is accessible.

**An interval with the same data.** Fix $0<r<1$. Allow any finite number of qubit wires, any joint quantum state (also classically flagged), and ordinary tensor products. Specify the local operations by generators and closure under composition, tensoring, convex randomization and classical control:

* classical channels, discards, wire permutations, one-wire unitaries and arbitrary fresh joint preparations independent of existing quantum inputs given the control,
* destructive measurements on chosen qubits, given by arbitrary POVMs preceded on each measured wire by $D_r(x)=rx+(1-r)\operatorname{tr}(x)\mathbf1/2$.

There are no additional entangling channels acting on existing inputs. These are genuine no-signaling quantum operations, and the tests still separate states since $D_r$ is invertible as a linear map. One assignment is ordinary quantum mutual information. A second first applies $E_S$, the product of $D_r$ on all qubits of $S$ and the identity on its classical wires, to both sides and evaluates the same quantum formula. These encodings commute with taking marginals and tensor by wires, so (1), symmetry, nonnegativity and the classical normalization hold. For each allowed channel $T:S\to R$ there is a quantum channel $T'$ with $E_R T=T'E_S$. Use the unchanged channel for permutations, one-wire unitaries, classical processing and discard, prepare the encoded fresh states, and perform the ideal POVM on the already encoded measured wires. These identities hold with any spectator, hence also for controlled and composed operations. Quantum DPI gives the required DPI. Checking only the isolated qubit marginal would not suffice here.

On a fair classical bit sent into orthogonal basis states of a qubit the attainable range is exactly
\[
                 [\,1-h_2((1-r)/2),\,1\,].
\]
The lower endpoint is forced by the allowed noisy readout and achieved by the encoded assignment. The upper endpoint follows from copying and is achieved by the original assignment. Convex combinations of the two assignments fill the interval, on one fixed theory with one fixed set of operations.

These examples separate the operational question from selecting between several entropy definitions. The dual test decides which inequalities hold in principle, while the structural arguments give explicit answers in the classes above. The latter do not classify all smooth convex bodies by shape alone.
