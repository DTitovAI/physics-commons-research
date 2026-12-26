# Which states forbid all local deterministic explanations of their support?

## 1. Two questions and the answers

We use the two notions in [PC-15462](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15462). In the **support** question, one copy, finite input sets and finite-outcome local POVMs are allowed. A contradiction means that every rule choosing one outcome per local input meets a zero joint Born probability somewhere. There is no communication, conditioning on successful trials, or requirement of genuine nonlocality against groups of parties. For a finite experiment this is equivalent to having zero local fraction. Indeed any everywhere-supported deterministic rule can be subtracted with some positive weight, and a nonzero local part contains such a rule. An infimum of local fractions over a sequence of experiments is a different question.

In the **strict** question each equation is a product of local observables with a definite eigenvalue on the state. Each local observable must be assigned one of its eigenvalues consistently across the equations. The contradiction must follow from these product equalities alone. A support contradiction can use other forbidden tuples.

The results are as follows.

1. A finite-dimensional test on the density matrix characterizes the support question for any number of parties and arbitrary finite local ranks, including mixed states. For bipartite pure states the test reduces to a strict polygon inequality for the Schmidt **amplitudes**.
2. Both unequal-rank examples on the card give support contradictions and neither gives a strict one. The first has explicit experiments even with projective measurements. In the second, each Charlie branch used in isolation permits a local support choice. Incompatibility of the choices across Charlie's two inputs is essential to the argument.
3. For strict products a stabilizer criterion separates a phase obstruction from a spectral obstruction. It is finite for finite projective stabilizer. We make no assertion of a uniform finite algorithm in the infinite stabilizer case. A state of ranks $(6,6,3)$ has a strict unitary contradiction and none with Hermitian operators of **any** spectra. Support contradictions never require complex outcome labels.

These questions and motivation come from [Erhard, Krenn and Zeilinger](https://arxiv.org/abs/1911.10006), in the discussion of asymmetric entanglement, and [Erhard et al.](https://arxiv.org/abs/1708.03881). For finite support terminology see [Liu et al.](https://arxiv.org/abs/2310.10600).

## 2. Eliminate the number of inputs

Compress to the local marginal supports. POVMs compress to POVMs, and conversely they extend by putting the complementary projection into one outcome. A party of rank one can be discarded. Write $P_x=xx^*$ for a unit vector $x$.

A flag in dimension $d\ge2$ is an ordered real orthonormal basis $H_1,\ldots,H_{d^2-1}$ of traceless Hermitian matrices, with inner product $\mathrm{Tr}(HK)$. It accepts a ray if the first nonzero entry of
$$
 (x^*H_1 x,\ldots,x^*H_{d^2-1}x)
$$
is positive. There is always a nonzero entry since $P_x-I/d\ne0$.

**Theorem 1.** A finite support contradiction exists if and only if for **every** tuple of local flags there is a tuple of accepted unit rays with
$$
 \mathrm{Tr}\left(\rho\bigotimes_i P_{x_i}\right)=0. \tag{1}
$$
The same test works for any fixed finite collection of states on common local spaces if one asks for simultaneous avoidance by a single rule. In the contradiction criterion (1) then needs to hold for at least one of the states.

**Proof.** It suffices to consider rank-one POVMs. Spectral refinement preserves forbidden tuples and any successful assignment for the refinement gives one for the original menu. If desired, the same new input can be duplicated under several labels. Every rank-one POVM $\{w_jP_{x_j}\}$ with $w_j>0$ meets the accepted side of any flag. Otherwise the sum of the weighted lists would be lexicographically negative, although it is zero by completeness. A tuple of flags with no accepted zero therefore gives a successful choice for every menu.

Conversely, suppose every finite menu admits choices avoiding zeros. Take the product of the finite discrete output sets indexed by party and by **all** finite rank-one POVMs on its space. Each avoidance constraint is closed and depends on finitely many coordinates. Every finite set of constraints is satisfiable by hypothesis. Compactness gives simultaneous choices on the entire product of menus. The argument also applies to avoidance for several states.

At a site let $S$ be the set of rays ever chosen, and put
$$
 B=\{P_x-I/d:[x]\notin S\}.
$$
The origin is outside its ordinary convex hull. A finite convex combination giving zero, multiplied by $d$, would yield a POVM all of whose rays were unchosen. Here the closure of the convex hull must **not** be substituted.

There is a flag accepting only rays in $S$. To see this, work initially in the whole traceless space. If the remaining $B$ is nonempty there is a unit linear functional nonpositive on it. For an origin outside the closed hull this follows by nearest-point separation. At the boundary it follows by a supporting hyperplane. The origin cannot be interior to the closed hull in the current space, since vertices of a small simplex enclosing it could then be approximated by convex combinations, keeping the origin inside. In lower affine dimension a normal to a containing hyperplane through zero also suffices when the closure contains zero. Take the functional as the next basis element, retain only the zero slice of $B$ and work in the orthogonal complement of all earlier elements. Finish arbitrarily if the set is exhausted. Since no centered rank-one projector is zero the process rejects every ray outside $S$. Finally, any tuple of rays ever chosen at the respective sites co-occurs for some tuple of inputs. It cannot be forbidden. This proves the equivalence. $\square$

In particular the test is a bounded list of real polynomial quantifiers for each tuple of local dimensions. Unitarily invariantly one may use any orthonormal coordinates for the traceless spaces. Lexicographic positivity is a finite disjunction of equalities and a strict inequality. Using standard real closed field quantifier elimination gives a decision for algebraic data, with a semialgebraic condition for general entries. For algebraic data on the yes side, a finite witness can also be found by increasing the input and outcome bounds and using the same decision method for each finite menu, with a disjunction of forbidden tuples for each deterministic rule. Existence proved above ensures termination. No small complexity bound is implied.

## 3. A sharp bipartite test

**Theorem 2.** Let $s_1\ge\cdots\ge s_d>0$ be the nonzero Schmidt amplitudes of a bipartite unit vector, with $\sum s_i^2=1$. It admits a finite single-copy POVM support contradiction exactly when
$$
                   s_1 < \sum_{i=2}^d s_i. \tag{2}
$$

A product vector has no contradiction. Otherwise use Schmidt coordinates $D=\mathrm{diag}(s_i)$, conjugate the Alice ray and write the forbidden relation as $x^*D y=0$. Conjugation also transports flags. Suppose avoidance flags exist with first forms $A,B$. Then for every $x$ with $x^*A x>0$, $B$ is nonpositive on $(D x)^\perp$. A positive subspace of dimension two could not avoid that hyperplane. Thus $B$ has exactly one positive eigenvalue, since it is nonzero and traceless. It has no kernel. Indeed if $z\ne0$ were a null eigenvector, an $A$-positive $x$ with $(D x)^*z\ne0$ exists by openness and invertibility. Adding a multiple of $z$ to a positive eigenvector of $B$ would put it in the forbidden hyperplane without changing its value.

Rescale $B$ by a positive scalar to have eigenvalues $1,-b_2,\ldots,-b_d$, with each $b_i>0$ and $\sum b_i=1$. For $w\ne0$, nonpositivity of $B$ on $w^\perp$ is equivalent to $w^*B^{-1}w\ge0$. In the eigenbasis this reads $|w_1|^2\ge\sum_{i>1}|w_i|^2/b_i$. If $w_1=0$ the positive axis is in the hyperplane. Otherwise solve for the first coordinate there and apply sharp weighted Cauchy–Schwarz. Hence
$$
 x^*D B^{-1}D x\ge0\qquad (x^*Ax\ge0).
$$
The boundary is included by continuity since $A$ has a positive direction. There is an orthonormal basis in which the diagonal of $A$ is zero, obtained by applying a unitary Fourier matrix to an eigenbasis. Summing in this basis gives $\mathrm{Tr}(D^2 B^{-1})\ge0$.

Let $v_i$ be the eigenvectors of $B$ in the same order and $r_i=\|D v_i\|$. Then
$$
 0\le r_1^2-\sum_{i>1} r_i^2/b_i
 \le r_1^2-\left(\sum_{i>1}r_i\right)^2
 \le s_1^2-\left(\sum_{i>1}s_i\right)^2 .
$$
For the last step use $r_1\le s_1$ and $\sum_i r_i\ge\sum_i v_i^*D v_i=\mathrm{Tr}\,D$. At equality $s_1=\sum_{i>1}s_i$ this forces $r_1=s_1$. Consequently the positive line of Bob's first form must be a top eigendirection of his reduced state. This conclusion is intrinsic under independent changes of Schmidt bases. It will matter even when different states are tested with a common Bob flag.

Conversely put $L=\sum_{i>1}s_i$ and suppose $s_1\ge L$. At both sites start with the traceless score
$$
       |x_1|^2-\sum_{i>1}(s_i/L)|x_i|^2 .
$$
On the zero slice, with $x_1\ne0$, break ties by lexicographic positivity of the real and imaginary parts of $(x_i/x_1)_{i>1}$ in fixed order. These are signs of traceless Hermitian forms after multiplication by $|x_1|^2$, and the forms are mutually orthogonal and orthogonal to the first form. Normalize and complete the flag. Each accepted ray can be rescaled to have coordinate one in position one. Its weighted squared tail is at most $L$. By Cauchy–Schwarz the two tails cannot cancel $s_1$ in $x^*D y$ except at $s_1=L$ with both primary scores zero and tails exactly opposite. The tie-break excludes this last case. This completes the proof. $\square$

The strict side of the avoidance construction is related to the positive local component in [submission 7546](https://github.com/OpenRSI-Foundation/physics-commons/issues/7546). The equality case and the necessity via simultaneous separation are important here. The question of an exact single-copy condition is raised in the discussion of [Renner et al.](https://arxiv.org/abs/2604.26605) and in the concluding chapter of [Lobo's thesis](https://inspirehep.net/files/fbbfb18b81253b063cc94f67bd7bb095). Theorem 2 concerns finite experiments with arbitrary POVMs. For example it gives $0<\gamma<2$ for amplitudes proportional to $(1,1,\gamma)$. At $\gamma=0$ there are only two nonzero amplitudes. This does not compute the projective local fraction studied in [submission 7547](https://github.com/OpenRSI-Foundation/physics-commons/issues/7547).

## 4. The two states on the card

Write parties in the order Alice, Bob, Charlie. All the input lists below are fixed before the run.

### 4.1. The photonic state

For
$$
  \psi=(|000\rangle+|111\rangle+|221\rangle)/\sqrt3
$$
Charlie measures once in the sign basis. For either outcome $\sigma=\pm1$ the conditional state on Alice and Bob is a maximally entangled qutrit pair with $D_\sigma=\mathrm{diag}(1,\sigma,\sigma)$ applied to Bob. Both branches satisfy (2). To combine them, include the inputs for both tests on Alice and Bob, rotating Bob's effects by the corresponding $D_\sigma$. A deterministic Charlie chooses one sign. On the sublist for that sign the other parties must then fail somewhere. This uses every trial. The actual settings never depend on Charlie's outcome.

Here are two explicit implementations.

* Use the four-by-twelve Hesse design of [submission 252](https://github.com/OpenRSI-Foundation/physics-commons/issues/252), based on the four-basis approach of Renner et al., Theorem 3 and Section V. With $\zeta=e^{2\pi i/3}$, take the coordinate basis and the triples $(1,\zeta^a,\zeta^{b-a})$, $a=0,1,2$, at $b=0,1,2$. Call the twelve rays lines. Alice uses the conjugate bases. The nine points are the rays $e_i-\zeta^a e_j$ for $i<j$. A Bob input for a line $l$ has effects $P_l$ and $(2/3)P_p$ for the three points perpendicular to $l$, using unit projectors. Conjugate every effect by $D_\sigma$ for its sign list. Thus four Alice inputs, at most 24 Bob inputs and one Charlie input suffice. On the matching branch a zero occurs precisely for orthogonal reported rays in the original coordinates. Integer arithmetic in [check.py](check.py) verifies completeness and finds that 72 of the 81 Alice words are excluded by one Bob input each, and nine by eight inputs each, in each branch.
* For a projective implementation use the Peres set, see [Gould and Aravind](https://arxiv.org/abs/0909.4502), Table 1. Take all distinct real rays from signed permutations of $(1,0,0),(1,1,0),(0,1,\sqrt2),(1,1,\sqrt2)$. On each side use all 16 orthogonal triples and complete each of the 24 additional orthogonal pairs to a basis. Include the two conjugated lists on Bob as above. On the matching branch identical basis labels force identical answers. A ray chosen in one basis must be chosen in any other containing it, since all alternatives there are orthogonal. This would select exactly one ray per original triple with no perpendicular selected pair. The same script checks impossibility by extending an independent selection one triple at a time using exact arithmetic in $\mathbb Z[\sqrt2]$.

### 4.2. The equal-slice-rank state

Let
$$
 \eta=(|000\rangle+|110\rangle+|121\rangle+|211\rangle)/2 .
$$
Both states have local ranks $(3,3,2)$, as follows from their single-party reduced supports. Each is genuinely tripartite entangled since all three ranks exceed one.

Give Charlie the two equatorial bases whose bras have component ratios $z=\pm1$ and $z=\pm i$, respectively. For any of the four answers the conditional coefficient matrix, ignoring a nonzero scalar, is
$$
 M(z)=\begin{pmatrix}1&0&0\\0&1&z\\0&z&0\end{pmatrix}.
$$
The singular values are $\varphi,1,\varphi^{-1}$ with $\varphi=(1+\sqrt5)/2$. Indeed the two by two block of $M^*M$ has trace 3 and determinant 1. This is **equality** in (2). Each separate state admits avoidance. However Bob's largest Schmidt line is simple and changes between the two bases. For $z$ real and $w$ imaginary from these lists the commutator of the blocks
$\left(\begin{smallmatrix}2&z\\\bar z&1\end{smallmatrix}\right)$
and its $w$ counterpart has determinant 6, so they have no common eigenvector. Bob's reduced matrices in the ket convention are the transposes of these Gram matrices up to scale, which preserves the obstruction.

Fix one answer in each Charlie basis. Simultaneous avoidance on all Alice and Bob menus for the resulting pair of states would, by Theorem 1, give common flags. The equality argument in Theorem 2 would force Bob's first form to have a single positive line common to both top Schmidt lines. This is impossible. Hence a finite refuting menu exists for each of the four possible Charlie answer pairs. Take their union. This proves finite support AVN without postselection. For an independent way to specify a terminating search for the Alice and Bob menus, use the algebraic procedure after Theorem 1 for each pair. We do not supply a small explicit menu for $\eta$.

## 5. Strict products

### 5.1. Reduction to unitaries

For any pure state restrict to the local supports. In a nonzero product eigenvalue equation each local operator maps its support onto itself. Indeed the new local support is contained in the image of the old and has the same dimension. For a finite-dimensional normal operator an invariant subspace is reducing, as seen by polynomial interpolation of its spectral projections. The restriction is invertible and normal.

An equation with eigenvalue zero must involve a factor singular on the full space which occurs in no equation with nonzero eigenvalue. Otherwise each factor would be injective on its local support and their tensor product would be injective there. Assign zero to every such unused singular observable and assign any spectral value to other unused ones. Thus zero equations add no obstruction. Conversely, a finite nonzero-eigenvalue contradiction on the supports extends to larger spaces by adjoining copies of existing eigenvalues to the local operators.

For a **finite** list of nonzero equations on the supports replace each local eigenvalue $z$ by
$$
 \chi_t(z)=(z/|z|)\exp(i t\log |z|).
$$
Apply this map by spectral calculus. Products and eigen-equations are respected since $\chi_t$ is multiplicative. Choose one real $t$ injective on the finite set of occurring nonzero eigenvalues, product candidates and required products. For two distinct numbers the excluded parameters form at most a discrete countable set. Thus a solution of the unitary equations would lift to a solution of the original list. Polar parts alone need not be injective. We have proved equivalence of existence of a strict contradiction with normal observables and with unitaries. For Hermitian products we retain a further feature. The encoded unitary at a site has exactly the original spectral subspaces.

### 5.2. A stabilizer and linear-span criterion

Here is one state invariant for the strict question, including non-involutory spectra. It uses only the full projective local unitary stabilizer $K$ of the ray on the local supports. For each local projection of $K$ fix a unitary representative $U_{i,g}$ of each projective class $g$, taking $I$ for the identity. For $k\in K$ let $\lambda(k)$ be the eigenvalue of the product of the chosen representatives on the state. Form the free abelian group $F$ with generators $e_{i,g}$ for nonidentity classes at each site, and write $e_{i,1}=0$. Put $r_k=\sum_i e_{i,k_i}$ and $R=\langle r_k\rangle$.

* If some finite integer relation $\sum n_k r_k=0$ has $\prod\lambda(k)^{n_k}\ne1$, there is a strict contradiction.
* Otherwise extend the character $r_k\mapsto\lambda(k)$ of $R$ to a character $\xi:F\to U(1)$. In the complex group algebra of $F/R$ with basis $[a]$, form, for every generator $e=e_{i,g}$,
$$
 p_e=\prod_{\mu\in\mathrm{spec}(U_{i,g})}(\xi(e)[e+R]-\mu[0]).
$$
There is a strict contradiction exactly when $[0]$ lies in the complex **linear span** of all translates $[a]p_e$. The choice of extension does not affect the test.

To prove this, a global spectral assignment to the representatives is exactly a character on $F$ with the required values on $R$ and on each generator subject to its spectrum. Such an assignment extends to scalar multiples by scaling. Conversely, if all finite lists are satisfiable, apply compactness to the finite spectral choices of the representatives and all stabilizer rows. This supplies a global assignment. The first obstruction follows immediately. A character extends by adjoining generators one at a time, picking a root if a smallest positive multiple is already in the domain, and using the maximal extension principle for arbitrary groups. The same argument works into $\mathbb C^\times$.

In the second case a successful assignment divided by $\xi$ gives evaluation on $F/R$ killing every $p_e$ and taking $[0]$ to 1. Conversely, if the span misses $[0]$, the equations $p_e=0$ have a simultaneous character solution. For detail, restrict any finite family to the finitely generated subgroup generated by the corresponding classes. Its group algebra is a finitely generated commutative complex algebra. The generated ideal is proper since even the larger span misses 1. By the weak Nullstellensatz it has a complex point, giving a character into $\mathbb C^\times$. On the generators of that subgroup the roots force modulus one, so this character is unitary and extends to the full quotient. The space of unitary characters is closed in the compact product of circles. The finite intersection property gives all equations simultaneously. Multiplying by $\xi$ proves the assertion.

For finite $K$, relation consistency is integer linear algebra and the span computation is finite after including the monic spectral polynomials. Explicitly one may work in the product of copies of $\mathbb C$ indexed by the finite spectral grid before imposing the stabilizer rows, and test the ideal generated there by the row differences. This is evaluation modulo the square-free spectral polynomials in each variable. For arbitrary $K$ the span criterion is algebraic and may be infinite. In particular we have not bounded the number of group elements needed as a function of the ranks.

### 5.3. Impossibility for the two examples

Represent a tripartite tensor by its matrix pencil $M(z)$ obtained by contracting the third index with a row $z$. For a unitary symmetry $A\otimes B\otimes C$ with phase $\lambda$,
$$
             A M(z C) B^T=\lambda M(z).
$$
Consequently the change of variables preserves the vanishing hyperplanes of the determinant with their multiplicities.

For $\psi$ the determinant is proportional to $z_0z_1^2$. The two multiplicities force $C$ diagonal. The rank-one slice then fixes the first coordinate line for both $A$ and $B$. Reading the eigenvalues on the first line at every site satisfies every row, by the nonzero coefficient of $|000\rangle$. This recovers the obstruction already on the card.

For $\eta$ the determinant is proportional to $-z_0 z_1^2$. Although both coordinate slices have rank two, multiplicities again force $C$ diagonal. Their two local images, on either party, are the coordinate planes spanned by indices $0,1$ and $1,2$. A unitary preserving both is diagonal. The same $|000\rangle$ assignment works. Section 5.1 transfers both conclusions to arbitrary finite normal lists, including singular factors.

## 6. When complex phases matter

Take the pure state
$$
 \Omega=\frac{1}{\sqrt{15}}\sum_{j=0}^2\sum_{r=0}^1
 d_r\,|j,r\rangle_A |j,r\rangle_B |j\rangle_C,\qquad (d_0,d_1)=(1,2).
$$
It is a qutrit GHZ state times a nonmaximal auxiliary pair between Alice and Bob. Its ranks are $(6,6,3)$, so it is entangled across every bipartition. The auxiliary factor is explicit. We do not claim irreducibility under extraction of bipartite factors.

Let $X$ be the cyclic forward shift on three levels, $\zeta=e^{2\pi i/3}$, $t_a=2\pi a/9$ for $a=0,1,2$, and
$$
 X_a=D_a X D_a^*,\qquad D_a=\mathrm{diag}(1,e^{it_a},e^{2it_a}).
$$
Act trivially on the auxiliary levels. For $a+b+c=0\bmod 3$ the product shifts all three labels together with phase $\zeta^{(a+b+c)/3}$, including at the wrap since $e^{-2i\sum t}=e^{i\sum t}$. These nine equations have no deterministic spectral solution. If the three functions of reported cube roots of unity existed, multiply each value at input $a$ by $e^{-it_a}$ and divide the resulting function by its value at zero. Write the functions as $f,g,h$. Then $f(0)=g(0)=h(0)=1$ and
$$
       f(a)g(b)h(-a-b)=1
$$
on $\mathbb Z/3$. Setting one input to zero gives $f=g$ and $h(-a)=1/f(a)$, hence $f(a+b)=f(a)f(b)$. This contradicts $f(1)^3=\zeta^{-1}$.

Now suppose a finite list of **Hermitian** products gives a strict contradiction. Apply Section 5.1 with a common generic $t$ and consider each encoded unitary symmetry. The pencil is $\mathrm{diag}(z_0,z_1,z_2)\otimes \mathrm{diag}(1,2)$ up to normalization. Its rank-two locus consists of the three coordinate lines with zero removed, so $C$ is monomial. If $C|j\rangle=c_j|\pi(j)\rangle$, comparing slices shows that $A$ and $B$ carry block $j$ to block $\pi(j)$. Within the block the relation is
$$
 c_j A_j D B_j^T=\lambda D,\qquad D=\mathrm{diag}(1,2).
$$
Multiplying by its adjoint on either side gives $A_jD^2 A_j^*=D^2$ and the corresponding condition for $B_j$. Thus the auxiliary label is preserved individually.

Each local encoded unitary has the same eigenspaces as its source Hermitian matrix. A three-cycle of blocks would restrict on an invariant three-dimensional coordinate space to a phased cyclic permutation. Its three eigenvalues differ by cube roots of unity. This alone does **not** contradict Hermiticity of the source for an arbitrary encoding. Choose $t$ in Section 5.1 additionally so no two eigenvalues of any single source matrix have encoded ratio $\zeta$ or $\zeta^2$. This is possible since for two nonzero real eigenvalues of equal modulus their ratio is $\pm1$, and the other pairs exclude only countably many parameters. A three-cycle is therefore impossible.

The shared permutation has a fixed point. At each site choose its smallest fixed label, and at Alice and Bob take auxiliary label zero. This prescription depends only on the local encoded matrix. Those coordinate vectors are eigenvectors and the corresponding product coefficient in $\Omega$ is nonzero. Taking that coefficient in the eigen-equation shows the product of the assigned eigenvalues is exactly the required one. Section 5.1 lifts the assignment back to the Hermitian list, a contradiction. This proves the claimed separation even when Hermitian spectra are unrestricted.

For a support experiment, in contrast, any normal measurement can be encoded by distinct real labels on the same spectral projections. This preserves all probabilities. General POVMs already have positive Hermitian effects and can be implemented projectively with local ancillas by the standard isometry $v\mapsto\sum_j\sqrt{E_j}v\otimes |j\rangle$. This does not assert a projective realization on the original space for every POVM. Complex labels can therefore matter for strict multiplication rules but are unnecessary for finite support AVN. We make no optimization claim for unspecified noise thresholds, Bell ratios or numbers of inputs.
