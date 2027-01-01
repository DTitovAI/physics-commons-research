# An integral-exponent counterexample with seven distinct channels

## 1. Answer

The answer to [PC-91684](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91684) is **no**. In a unitary finite orbifold we obtain a self-conjugate external primary of chiral weight $9$. Its square has seven simple summands, of weights
$$
             0,\ 2,\ 4,\ 8,\ 9,\ 12,\ 13 .
$$
Each leading three-point coupling is nonzero. Thus in the core convention of [Govindarajan, Jain, Sadanandan and Tripathy](https://arxiv.org/abs/2609.19904v2), (2.15), all the exponents are integers. Yet one squared orthogonal crossing entry is
$$
                      \boxed{(3-\sqrt5)/20}.
$$
This concerns the field in Conjecture 3.1 for general rational CFTs as specified on the card. It does not concern its restriction to Virasoro minimal models. The channels are labeled by the rational chiral algebra of the orbifold. The scalar differential equation may have apparent singularities, as allowed by the question.

## 2. A unitary model and the electric fusion rule

Use 32 sites indexed by $E=\mathbb F_2^5$, each with **two** critical diagonal Ising CFTs. Add two independent compact free bosons at the self-dual radius. Denote the product chiral vacuum algebra by $V$, using the Ising vacuum VOAs and the two level-one $A_1$ current algebras (rank-one even root lattices). The total central charge is 34. All transformations below act on the full theories on both sides.

Index the coordinate vectors $e_i$ cyclically modulo 5. Use the following finite group $G$.

* At each site $x$, interchange its Ising copies if $q(x)=1$, where $q$ ranges over all binary polynomials of degree at most two, in square-free form. Call this elementary abelian group $B$.
* Translate the sites by $E$. Also allow the dihedral group $D_5$ of order 10 to permute the coordinates by $i\mapsto i+1$ and $i\mapsto-i$. Both actions preserve the sign group by substitution.
* Simultaneously with the dihedral generators act on **each** circle by a fifth-period shift and reflection, respectively. Include one further independent simultaneous half-period shift $b$ of the circles.

Thus $G=(B\rtimes(E\rtimes D_5))\times\langle b\rangle$ is solvable. On the self-dual circle the two planar currents are real combinations of the charge $+1,-1$ currents, and the third current has charge zero. The shift through angle $\theta$ rotates the plane by $\theta$, and reflection interchanges the two charged currents and negates the third. This follows also from the vertex operators at the self-dual radius. Use the sum of the two copies of each current, denoted by $J^1,J^2,J^3$, so their level is two, with two-point coefficient 1. See [Ginsparg](https://arxiv.org/abs/hep-th/9108028), §§8.3, 8.7.

Use the ordinary symmetric orbifold by $G$, with no discrete torsion. Here the group is realized by permutations of identical spin models and geometric circle isometries with no antisymmetric tensor background. In particular one can couple the product to flat finite bundles by relabeling Ising layers and using circle fields with these transition functions. The actions and measures agree on overlaps. Summing over such bundles with finite gauge normalization is the ordinary nonchiral gauging, with positive Hilbert spaces from the invariant subspaces in the twisted sectors. On the sphere with invariant untwisted insertions only the trivial bundle occurs, so normalized correlators are the parent correlators. Equivalently the correlator below is already realized in the unitary product theory with rational chiral subalgebra $V^G$, by taking the singlet combination explicitly.

We use two standard orbifold results, in the following precise form.

1. $V$ is simple, regular, self-contragredient and nonnegatively graded (tensor products of unitary Ising minimal and positive-definite lattice vacuum algebras). [Carnahan and Miyamoto, Corollary 5.25](https://arxiv.org/abs/1603.05645) gives regularity and the same properties for $V^G$. The fixed algebra inherits unitarity.
2. Write $V=\bigoplus_\chi L_\chi\otimes M_\chi$, with $L_\chi$ irreducible $G$-representations and $M_\chi$ the multiplicity spaces. For the summands of this ordinary VOA the $M_\chi$ are distinct irreducibles of $V^G$ and their fusion is the ordinary representation tensor product. See [McRae, Theorem 3.2, Corollary 4.8 and the finite solvable case on p. 29](https://arxiv.org/abs/1810.00747). The action is faithful and there is no abelian intertwining algebra twist. The tensor maps come from the vertex products. In particular projecting the representation indices of a vacuum correlator onto a simple summand gives the corresponding channel, with no additional twisted channels in this fusion.

We will compute the normalization from the actual full correlator.

## 3. The primary and its seven summands

At site $x$ take $\tau_x=\sqrt2(T_{x,1}-T_{x,2})$. This has norm one, weight two, and is odd under the interchange. It is primary for the sum stress tensor because the central terms cancel. Each site has no vacuum states of weight one, and its first odd state is the unique line of $\tau_x$. Put
$$
 H_i=\langle e_i,e_{i+1}\rangle,\qquad
 U_i=\sum_{S\in E/H_i}\ \prod_{x\in S}\tau_x,\quad
 \theta_i=2\pi(i+1/2)/5,\quad
 \Phi_i=U_i(\cos\theta_i J^1+\sin\theta_i J^2).
$$
Here each $S$ is an affine plane of four points. Under $q\in B$, $\Phi_i$ has sign $(-1)^{q_{i,i+1}}$, where the exponent is the coefficient of $x_i x_{i+1}$. Indeed the sum of $q$ on any such plane is this coefficient modulo two. These five signs are independent. Translations act trivially, $b$ acts by minus one and $D_5$ permutes the edge indices. The half-step in $\theta_i$ makes reflection send $i$ to $-i-1$, exactly as on the planes.

The five real fields span an irreducible signed permutation representation $L$ by distinct characters and transitivity. After common normalization the scalar field is
$\sum_i\Phi_i\overline{\Phi_i}$ up to a positive scalar, using the conjugate right movers. The singlet identifies a single vector in $M_L\otimes\overline{M_L}$. It is self-conjugate. We check the lowest weight below.

For an orthonormal basis $u_i$ of $L$, the diagonal part of $L\otimes L$ is spanned by $u_i\otimes u_i$. It decomposes into the trivial representation and the two real harmonic planes of frequencies 1 and 2, each irreducible over $\mathbb C$ under $D_5$. Off the diagonal take the symmetric and alternating combinations of $u_i\otimes u_j$ and $u_j\otimes u_i$ at cyclic distance $d=1,2$. Each of the four spaces has dimension 5 and is irreducible: the five distinct $B$-characters of unordered pairs are permuted transitively and each has a single line in the space. The two distances use disjoint characters and the two signs at one distance are distinguished by the reflection exchanging the two edges. This gives seven inequivalent summands of total dimension 25. All have trivial translation and half-shift action.

## 4. Lowest weights and couplings

### 4.1 The support calculation

Decompose a tensor state according to the set $S$ of odd Ising sites. Its character on $B$ is $(-1)^{\sum_{x\in S} q(x)}$. The characters needed here have zero constant and linear parts, so $|S|$ is even and $\sum_{x\in S}x=0$ over $\mathbb F_2$. The matrix
$$
                         W(S)=\sum_{x\in S}xx^{\mathsf T}
$$
is then alternating, is invariant under translating $S$, and encodes the quadratic coefficients of the character. The target for $\Phi_i$ is $e_i\wedge e_{i+1}$, using $a\wedge b=ab^{\mathsf T}+ba^{\mathsf T}$. For a pair it is the sum of the two such matrices. The ranks are respectively 2, 2 for adjacent edges and 4 for disjoint edges.

For nonempty $S$, translate one point to zero. The remaining vectors sum to zero, so the rank of $W$ is at most the dimension of their span, at most $|S|-2$. At equality the span is exactly $\operatorname{im}W$. A rank-two minimum is its four-point plane up to translation. A rank-four minimum is also unique up to translation at fixed $W$. Here is a small exhaustive count for that last fact.

In four binary dimensions six distinct points spanning affinely with sum zero are the affine images of
$\{0,e_1,e_2,e_3,e_4,e_1+e_2+e_3+e_4\}$.
Any ordering of the first five points of such a set is an affine frame by the single affine dependence. The model has nonsingular alternating matrix $I+\mathbf1\mathbf1^{\mathsf T}$. All nonsingular alternating matrices are congruent. For a fixed target the admissible linear parts number $15\cdot8\cdot3\cdot2=720$, by counting symplectic bases. With 16 translations and $6!$ orderings this gives 16 sets. None has a nonzero translation period, since the sum of three pairs along a nonzero period would equal the period. Thus this is one translation orbit. This count takes place inside the image plane of dimension four after an initial translation.

The minimal site energy is twice the minimum support size, and at that weight there is just one vector per support, a product of $\tau$'s. Translation invariance therefore gives just one line at the minimum for each of the above characters. Any coordinate reflection preserving the character acts positively on that sum. For $L$ one must also be odd under $b$, costing at least one further weight. The displayed $\Phi_i$ attain $8+1=9$.

### 4.2 Pair characters

For distance $d=1,2$, put $m=4,6$ respectively. The minimal weight $2m$ must have the positive exchange sign by Section 4.1 and the auxiliary vacuum. The negative sign costs at least one more integer grade. Both bounds are attained in the product of the specified external fields.

In fact $H_i,H_j$ have intersection of size two or one, respectively. Cosets meeting in such intersections give exactly $m$ points in the symmetric difference. Contract the common sites to their vacuum terms. Each surviving minimum product has a positive coefficient in the site expansion. The current double pole multiplies this sum by $\cos(\theta_i-\theta_j)\ne0$ in the symmetric channel. The single pole in the $J^3$ direction multiplies the same sum by a nonzero imaginary multiple of $\sin(\theta_j-\theta_i)$ in the alternating channel. Site descendants coupled to the auxiliary vacuum cannot cancel this projection. The resulting weights are $8,9,12,13$.

### 4.3 Diagonal harmonics

The constant channel starts at the vacuum. For the other two diagonal channels require trivial $B,E,b$ action. Through weight three the only Ising contributions besides the vacuum are one even stress tensor or its derivative, summed over all sites for translation invariance. Thus they are dihedrally trivial. In the auxiliary vacuum algebra a charge $r$ has weight at least $|r|$ by the current generators. Only even charges are allowed by $b$. Through grade three the only frequencies besides zero are therefore $\pm2$. The frequency-two harmonic costs at least two grades, frequency one at least four.

At weight two the current product contains a nonzero charge-two contribution from a positive charge current in each of the two independent auxiliary factors, with coefficient proportional to $e^{\pm 2i\theta_i}$ for the two signs. This survives the frequency-two projection. At weight four consider two different sites at separation $e_i+e_{i+1}$. Project onto the product of the two even site stress tensors and the auxiliary vacuum. In $U_i U_i$ only equal cosets can contribute to the all-even projection. The coefficient in question is nonzero by the stress term of $\tau_x\tau_x$ at the two sites, and the vacuum term at the others. No other $U_j U_j$ contains both sites in a single coset. Hence this coefficient survives the frequency-one projection. All claimed starts are genuine.

## 5. Normalization, crossing and the differential equation

Place the chiral fields in the order $\infty,1,z,0$, and write the parent chiral vacuum tensor of correlators as $C_{abcd}(z)$. It is invariant under $G$. Identify a four-index tensor with a matrix on $L\otimes L$ by grouping the first and last pairs. Since the seven summands are real and multiplicity-free, the seven orthogonal projectors $P_p$ onto them form a basis of invariant tensors. In particular
$$
 E_p=P_p/\sqrt{\dim p},\qquad C(z)=\sum_p f_p(z) E_p
$$
is the Hilbert–Schmidt orthonormal expansion. The invariant scalar four-point function is proportional to $\sum_{abcd}|C_{abcd}|^2=\sum_p|f_p|^2$, since the right movers are conjugates and the chiral fields lie in the parent vacuum. This fixes a positive pairing. Projecting on the last two labels selects the unique intermediate representation by Section 2. The nonzero leading products in Section 4 have a nonzero pairing on the other pair by radial reflection and positive norm (reversing a pair may introduce an overall sign). Thus these scalar functions are the channel blocks in the physical normalization, up to common scaling and individual phases.

The substitution $z\mapsto1-z$ interchanges indices $b,d$, with at most a common phase, since the external primary weights are identical integers and the parent functions are single-valued. The common core factor $[z(1-z)]^6$ is invariant. The crossing matrix is the real orthogonal matrix of this index permutation in the $E_p$ basis. For the diagonal harmonic of frequency one the unnormalized projector has
$$
 (P_1)_{ii,jj}=\tfrac25\cos(2\pi(i-j)/5)
$$
and vanishes elsewhere. For the positive distance-one projector $P_+$, $(P_+)_{ij,ji}=1/2$ for the ten ordered adjacent pairs and zero otherwise. Consequently
$$
 |\bar F_{1,+}|^2=
 \left(\frac{10(2/5)\cos(2\pi/5)(1/2)}{\sqrt{2\cdot5}}\right)^2
 =\frac{3-\sqrt5}{20}.                                             \tag{1}
$$

Finally the vacuum correlators are rational functions by locality in the ordinary chiral vacuum algebra (also seen directly below). After the core factor the seven orders at zero are
$$
              -12,-10,-8,-4,-3,0,1 .
$$
They are distinct, so the functions are linearly independent, with no logarithms. They form a basis of a scalar Fuchsian equation: use the monic Wronskian equation of order seven with this basis. At any point of the sphere, using a local parameter $w$, row reduction gives a constant change of basis with distinct Laurent orders $l_i$. The determinant of the rows of derivatives $(w\partial_w)^j$, $0\le j<7$, has leading coefficient a nonzero Vandermonde times the product of the leading coefficients, at order $\sum_i l_i$. Cramer's rule thus gives a monic equation in $w\partial_w$ with holomorphic coefficients, and its indicial roots are exactly the $l_i$. This also applies at infinity. Any extra singularities are apparent. At zero the original orders already suffice, and agree with $h_p-4h/3$. Hence $N=1$ and $\mathbb Q(\zeta_{2N})=\mathbb Q$, contradicting membership in view of (1).

The extra singularities really occur. At one and infinity the core orders are the same as at zero after constant changes of basis. For infinity use inversion, where the factor $z^{-18}$ in the transformation of the raw correlator cancels the ratio of the core factors. In a local parameter the ordinary Wronskian has order $-36-21=-57$ by the same Vandermonde calculation. For the Wronskian in $z$ at infinity, changing from $1/z$ adds $2\cdot21=42$, leaving order $-15$. The rational Wronskian therefore has $57+57+15=129$ zeros counted with multiplicity away from the three marked points, since the blocks have no further poles. They are ordinary analytic points of the blocks, though singular for the monic scalar equation. No conclusion about equations required to have only three singular points is intended.

## 6. Independent polynomial check

The accompanying [check.py](check.py) recomputes all seven starts by the stress and current Ward identities, independently of the minimum-weight count. Here are the conventions for reproducing it.

At a site an odd number of $\tau$'s vanishes by interchange, two give the normalized two-point kernel, and four give
$$
 1+z^{-4}+(1-z)^{-4}+
       8(1-z+z^2)/(z^2(1-z)^2).
$$
Indeed the three pairings have coefficient one. The connected stress term for central charge $c$ has numerator $2c(1-z+z^2)$ by the $TT$ OPE. The two independent copies of charge $1/2$ contribute additively, multiplied by $(\sqrt2)^4$. For the four current directions $a,b,c,d$ put $L=(a\cdot b)(c\cdot d)$, $M=(a\cdot c)(b\cdot d)$, $R=(a\cdot d)(b\cdot c)$. The double and simple poles and constant at infinity give
$$
 L/z^2+M+R/(1-z)^2+(R-M)/z+(L-M)/(1-z).
$$
These follow from the level-two double pole and the $i\epsilon^{abc}J^c$ single pole. The program clears $z^{18}(1-z)^{18}$ before the core normalization and multiplies the current part by 8 to use integer pairs for $\mathbb Q(\sqrt5)$. It sums $8^4$ coset tuples for each of seven patterns, checks the crossing substitution as polynomial identities and projects the diagonal and exchange combinations up to nonzero constants. The resulting orders are the seven weights in Section 1. This algebraic check supplements the orbifold and fusion arguments.

A second test forms all seven tensors $10P_p$ on all $5^4$ label tuples and takes their Gram matrices before and after exchanging $b,d$. If $G$ is the crossed matrix and $D$ is diagonal with the seven dimensions, the checks give the uncrossed matrix $100D$ and $G D^{-1} G=10^4 D$, as well as (1). All entries for this check are computed as integer pairs.
