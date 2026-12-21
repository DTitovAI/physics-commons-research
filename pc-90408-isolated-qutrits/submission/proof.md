# Pauli sectors of maximally entangled qutrits and 840 additional isolated labeled classes

Denis Titov · Independent researcher · [PC-90408](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408)

## 1. Results and scope

Fix the tensor factors, including their labels. Write AME for a pure state with maximally mixed marginals on up to half the sites. For six and seven qutrits the cutoff is three. LU means arbitrary one-site unitaries including phase. We address T5 of [Rajchel-Mieldzioć et al.](https://arxiv.org/abs/2508.04777) by the following partial results.

* The **full** seven-qutrit LU quotient contains at least **1,080 isolated points**. Besides the 240 stabilizer points in [#3772](https://github.com/OpenRSI-Foundation/physics-commons/issues/3772) there are at least 840 outside the entire LU saturation of stabilizers. Two explicit states supply 420 distinct labeled signatures each. Their isolation is tested against unrestricted perturbations.
* Suppose that, in some product basis, an AME on $n=6,7$ qutrits is a common eigenvector of at least $n-2$ independent Pauli operators. In this entire sector the LU quotient is finite. At six sites it consists of exactly the known six labeled stabilizer classes. No assumption of an extension to a stabilizer AME is needed.
* The extension step uses a separate finite lemma. Every pure two-qutrit state has a commuting plane on which **all** its Pauli expectations are nonzero.

Thus a continuous arc of pairwise inequivalent states at either length could have only finitely many points in the indicated sector. Whether such arcs exist elsewhere remains open. No exhaustion of the full quotient is asserted. The two constructions and their isolation (§§2–3) can be checked separately from the finite-sector theorem (§§4–8). All finite computations are in [check.py](../check.py), using integers or finite fields.

## 2. Two states

All label arithmetic is over $\mathbb F_3$, with $\omega=\exp(2\pi i/3)$. Let $\Gamma$ be the symmetric seven-site circulant with row 0110011, starting at the diagonal. Set
$$
 |G\rangle=3^{-7/2}\sum_z\omega^{\sum_{i<j}\Gamma_{ij}z_i z_j}|z\rangle,\qquad
 |s\rangle_G=Z(s)|G\rangle .
$$
Here $X(a)$ translates a word by $a$ and $Z(b)$ multiplies it by $\omega^{b\cdot z}$. The graph basis is orthonormal by Fourier orthogonality. In it a Pauli $X(a)Z(b)$ sends $|s\rangle_G$ to
$\omega^{-a\cdot s}|s+c\rangle_G$ up to a nonzero scalar independent of $s$, where $c=b-\Gamma a$.

Let $x=0000102,\ y=1001022$, and $B=\langle x,y\rangle$. Define
$$
 |i,j\rangle_*=\frac1{\sqrt3}\sum_{t=0}^2
 \omega^{2[t=2]+(j+i)t}|t x+(t+2j)y\rangle_G .
$$
These nine states are orthonormal by the disjoint triple supports for distinct $j$ and Fourier orthogonality in $i$. With $k_0=1/(\omega-\omega^2)$ put
$$
 \psi_M=\frac{|0,0\rangle_*+|1,0\rangle_*+k_0\sum_j|2,j\rangle_*}{\sqrt3},
 \qquad
 \psi_D=\frac{|0,0\rangle_*+|1,0\rangle_*+|2,1\rangle_*}{\sqrt3}.
$$
The factor $k_0$ has modulus $1/\sqrt3$. These are conditional choices in two incompatible bases for $M$, and a nonlinear row assignment for $D$. Both states share the five graph stabilizers corresponding to coefficient vectors orthogonal to $B$.

For a reproducible direct test let $z_s$ be the coefficient of $9\psi$ on $|s\rangle_G$. These are Eisenstein integers since $3 k_0=-1-2\omega$. They vanish off $B$. For every label of weight one to three the exact test gives
$$
 R(a,b)=\sum_{s\in B}\overline{z_{s+c}} z_s\omega^{-a\cdot s}=0,\qquad R(0,0)=81 .
$$
This is sufficient by the Pauli basis for each marginal. The loop chooses the support and runs over the eight nonzero pairs at each chosen site. It skips a sum only when $c\notin B$, where supports are disjoint. The functions witness and example implement the formulas, with complex conjugation $(a,b)\mapsto(a-b,-b)$ on $a+b\omega$.

## 3. Separation and isolation in the full space

For each four-set $S$, subtract $I/81$ from its density and take the operator Schmidt rank across each $j\mid S\setminus\{j\}$. These 140 indexed ranks are invariant under LU, since each operator basis changes invertibly. Terms supported on proper subsets vanish by §2. Flatten the remaining coefficient array with rows indexed by the Pauli at $j$. In using $R$ instead of expectations we must account for the Pauli phase. For the graph it is
$\lambda(a,b)=\omega^{Q_\Gamma(a)-a\cdot b}$ with $Q_\Gamma(a)=a^t\Gamma a/2$.
Indeed this follows by setting the output word equal to the input word plus $a$. Use $\lambda R$ for the flattenings. The common normalization can be dropped. In particular the rank test retains this phase even though the zero and derivative tests may drop it. Fraction-free elimination gives the following histogram after sorting the four ranks **within** each set.

| State | 2222 | 2466 | 2666 | 6666 |
|---|---:|---:|---:|---:|
| $M$ | 5 | 12 | 6 | 12 |
| $D$ | 5 | 0 | 18 | 12 |

A stabilizer AME on seven qutrits has exactly one independent stabilizer on each four-set. Indeed the projector expansion and tracing leave the subgroup supported there, whose size is $3^4\operatorname{tr}\rho_S^2=3$ by purity of the complementary marginal in the sense $\operatorname{tr}\rho_S^2=3^{-3}$. The two nonidentity terms are inverse, both of full support, and give rank two at each site. So neither state can be LU-equivalent to any stabilizer. The histograms separate the two families. Acting by all $7!$ permutations on each **unsorted indexed array** produces 420 different arrays per family. This gives a lower bound even if some states with the same array differ.

For isolation, complexify the real linearized equations for normalization and all Pauli expectations through weight three. Ket and conjugate components can then vary independently. The change from real and imaginary parts is invertible, and both a Pauli and its inverse up to phase are included. Dropping the nonzero row factor $\lambda$, each row is
$$
 \sum_{t\in B}\overline{z_t}\omega^{-a\cdot(t-c)}\,\delta z_{t-c}
  +\sum_{t\in B}z_t\omega^{-a\cdot t}\,\delta\bar z_{t+c}=0 .
$$
Thus the rows split into 243 blocks by $c+B$, each using nine ket columns in $-c+B$ and nine bra columns in $c+B$, including zero slots of the base point. Reduce the Eisenstein entries after conjugation by sending $\omega$ to a primitive cube root modulo 1009. A nonzero reduced minor certifies a nonzero complex minor. For both states the block counts by reduced nullity $0,1,2,3$ are $198,36,6,3$. The real kernel therefore has dimension at most $36+12+9=57$.

The phase and the $7\cdot8$ local traceless Hermitian generators multiplied by $i$ already give 57 independent vectors by maximal mixing on pairs. Equality follows. If there were inequivalent AMEs approaching this orbit, align each by minimizing its distance to the base point over the compact LU group. The normalized differences are perpendicular to the local tangent and have a convergent subsequence. Differentiability gives a unit limit in the kernel, a contradiction. The same applies after label permutations. This proves the first assertion, using the previously established 240 isolated points in [#3772, qutrits](https://github.com/DTitovAI/physics-commons-research/blob/08e8f805c3fb17a383b803d144dda9425c73aa02/pc-90408-ame-orbits/qutrits.md).

## 4. A completion lemma in dimension nine

A point is a projective Pauli label in $V=\mathbb F_3^4$ (identify a nonzero vector with its negative). A line is the set of four points of a two-dimensional totally isotropic subspace. Use the alternating form $Q((u,v),(r,s))=u\cdot s-v\cdot r$. There are 40 points and 40 lines. A pure two-qutrit vector has at least one line with no zero expectation.

Here is our finite proof. Use symmetrically phased Weyls $W_{u,v}=\omega^{u\cdot v/2}X(u)Z(v)$ and put $a(t)=\langle W_t\rangle$. Then $a(-t)=\overline{a(t)}$. For every $s$ the even function $h_s(t)=a(s+t)a(s-t)$ satisfies
$$
 9h_s(t)=\sum_{v\in V}\omega^{Q(t,v)}h_s(v).
$$
Insert the swap $9^{-1}\sum_b W_b\otimes W_{-b}$ on the two equal vectors to the right of $W_{s+t}\otimes W_{s-t}$. The phases combine to the symplectic pairing with $t$ and the new variable is $v=t+b$. Either sign in the exponent gives the same sum by evenness. On 41 coordinates (zero followed by the points) this gives the integer matrix EI in the program. Subtract from $9I$ the matrix whose zero column is one and whose other entries are 2 on orthogonal pairs and $-1$ otherwise.

Suppose the zeros meet every line. They then contain an inclusion-minimal blocking set $F$. Each point of $F$ has a private line, meeting $F$ just there. By extending an isotropic basis to a symplectic basis, the incident point and line can be moved to any fixed flag. Only the zero pattern and the Fourier identities enter this enumeration.

1. The function blocked fixes that flag, excludes the other three points of its line, and branches on a still unhit line by its first selected available point. Earlier alternatives are removed in that branch. It maintains the sets of lines hit once and more than once, pruning as soon as a selected point has lost all private lines. This is irreversible. Exhaustion gives 220,833 minimal sets at the fixed flag.
2. The function orbits discards only images under compositions of explicit symplectic transvections $x\mapsto x+Q(x,v)v$. Full generation is unnecessary. This leaves 87 tests. In one, $F$ contains every point of $p^\perp$ except possibly $p$. But with $f(t)=|a(t)|^2$, the identity at $s=0$ gives $\sum_{\rm points}f=4$ and $\sum_{t\in p^\perp,\ t\ne0} f(t)=1+3 f(p)$ counting projective points. This precludes that pattern.
3. For the other 86, keep a set of candidate points plus zero and all possible pairs among them. For each center $s$ omit every column $t$ of EI whose pair $\{s+t,s-t\}$ has already been forbidden. If a coordinate must vanish on the remaining kernel, that pair cannot coexist. The function keep uses exact integer elimination, testing for a row with just one nonzero entry after elimination. Both signs of the center give the same test. Delete a point if it cannot occur with itself or zero. Repeating these steps only removes impossible pairs.
4. The true support must be a clique among the remaining pairs. Recurse on each maximal clique if smaller, omitting zero-free branches and those with fewer than four nonzero projective points since $f\le1$. The clique recursion branches on vertices outside the neighborhood of a pivot, including the pivot itself if available. Every maximal clique must use at least one such vertex or include the pivot. The excluded set prevents repetitions. All 86 branches die. This proves the lemma.

## 5. From arbitrary Pauli symmetry to the finite list

Independence refers to labels over $\mathbb F_3$. Simultaneous Pauli eigenoperators on a nonzero vector commute. Select a rank $n-2$ isotropic subspace $H$ and use the actual common eigenvalues. The eigenspace has dimension nine by the stabilizer projector expansion. The quotient $H^\perp/H$ is the two-qutrit Pauli space. To see this, extend a basis of $H$ to a symplectic basis and use the two remaining clock and shift pairs. Joint eigenvectors of the two clocks are cycled by the shifts to form an orthonormal basis. Operators outside $H^\perp$ have zero expectation.

Apply §4 to this logical vector. Both signs of every point in its active plane have nonzero expectation. Therefore the inverse image of the plane in $H^\perp$ contains no nonzero label of weight at most three, since representatives of a logical label differ only by a scalar on this sector. It is a maximal isotropic space. A common eigenvector extending the chosen eigenvalues is a stabilizer AME, by its projector expansion. It lies in the same nine-dimensional sector. **This does not assume that the starting vector is a stabilizer.**

We now use [Danielsen, Table 3 and §7](https://arxiv.org/abs/0801.3773) as in #3772. Up to a site permutation and local Clifford operations the stabilizer AME can be taken as the graph with row 001110 at six sites, and 0110011 or 0022220 at seven. The code distance is four, since projection off any four sites has a nonzero kernel at both lengths and smaller supports are excluded. The states cannot split across a cut by maximal mixing. Eigenvalue phases can be reset by Pauli operators. Only finitely many permutations are used, and we return to labeled parties in the conclusions.

In graph coordinates the sector is spanned by $|t\rangle_G$ with $t$ in a syndrome plane $B=\langle x,y\rangle$, the annihilator of the coefficient subspace of $H$ in graph generators. The syndrome of a small Pauli is $c=b-\Gamma a$. Only $c\in B$ contributes. If $c=ix+jy$, the logical label is
$$
 (i,j, a\cdot x,a\cdot y)
$$
using negative clock coordinates by the graph action. This reverses the alternating form, harmless for orthogonality and the even Fourier equations. Every such nonidentity label from weight at most three must have zero expectation. Conversely these zeros suffice. Mark the points arising from weight one as local.
## 6. The sector computation and the ordinary cases

Here are counts of syndrome planes, **not** counts of LU orbits.

| Graph | Line | Central | Two local | Four local | Four charts | Covered rows | Local rows |
|---|---:|---:|---:|---:|---:|---:|---:|
| 001110 | 8350 | 2400 | 240 | 6 | 15 | 0 | 0 |
| 0110011 | 89558 | 9485 | 336 | 7 | 0 | 70 | 7 |
| 0022220 | 89558 | 9485 | 336 | 7 | 0 | 70 | 7 |

The function sectors enumerates planes using the first two of their four sorted projective points. The total checked is $(3^n-1)(3^n-3)/48$. It groups them by cyclic shifts and, at seven sites, by the local Clifford permutation from #3772. Explicitly, let $P e_i=e_{3i\bmod 7}$, $m=2,1$ respectively. The Pauli map $(a,b)\mapsto(Pb,P(2a+mb))$ preserves the graph label space by $\Gamma P\Gamma=P(2I+m\Gamma)$, checked on the basis vectors. It acts on syndromes by $c\mapsto mPc-\Gamma Pc$. This justifies testing one representative and weighting by its orbit size. With fewer than two local points the function restrict applies exactly the product tests and clique recursion of §4. Any removed coefficient vanishes on the branch. The function kind checks the sufficient conditions below on every surviving mask. The labels in the table refer to these tests.

**Line.** Support restricted to a commuting line makes the density diagonal in its joint basis. Purity makes the vector a stabilizer. A logical stabilizer lifts to a physical one by adjoining $H$.

**Central.** All remaining points commute with a common nonidentity label. The Pauli expansion of the density implies one more Pauli symmetry. We explain the rank $n-1$ case in general. Use the same reference stabilizer when it shares the symmetry, or choose a new one by taking any nonzero logical expectation of the remaining pure qutrit. Its direction gives an active commuting line in the one-logical-qutrit sense and extends the stabilizer as in §5.

In this three-dimensional sector at least two forbidden Pauli directions force a stabilizer. Indeed change the two directions to $Z,X$ by a logical Clifford. Uniformity in the first basis gives a flat vector. The three successive cyclic phase ratios sum to zero by the second condition and have product one. They are therefore $1,\omega,\omega^2$ in some order. The phases are quadratic up to a constant since every permutation of three residues is affine. This is a stabilizer state. If there is just one forbidden direction the entire flat torus in its basis is allowed. If there are none the whole projective space is allowed. In either case a nonconstant smooth curve through the reference has a nonzero velocity after removing phase. In graph coordinates it occupies the two nonzero slots in the syndrome line. By the full tangent equality at the reference ([#3772, §2 of the ternary check](https://github.com/DTitovAI/physics-commons-research/blob/08e8f805c3fb17a383b803d144dda9425c73aa02/pc-90408-ame-orbits/qutrits.md)), this requires a weight-one syndrome there, since local generators only use those slots. Its Pauli supplies a forbidden logical direction, excluding the empty case. Diagonal phases of that physical Pauli act transitively on the flat torus. This proves LU equivalence to a stabilizer.

**Two or four local points.** A weight-one Pauli syndrome specifies its label uniquely, since the difference of distinct lifts would be a stabilizer of weight at most two. Two directions on the same site supply all four. Directions on distinct sites cannot have a third weight-one direction in their span, by the same argument with weight three.

For one site the nine-dimensional sector is obtained by applying an arbitrary one-site matrix to the reference. Its nine Pauli images are orthogonal. The one-site marginal forces that matrix to be unitary. For distinct sites take the joint eigenbasis of the two local Paulis on the sector. The nine eigenvalue pairs occur once, since the nine products acting on the reference are orthogonal. The physical pair marginal forces equal modulus for all nine coefficients. Choose the phases of this basis so that the reference is uniform. This is a logical Pauli basis, since the two labels have independent shifts on the original graph slots and those slots have a complementary diagonal Pauli plane. One can therefore choose pure translation operators in the new basis fixing the reference.

By the finite test there is a forbidden operator moving at least one of these two coordinates. It cannot move both. Every separate rephasing of rows and columns of the uniform reference comes from local operations. For a shift nonzero on both coordinates the nine terms in its expectation would have distinct characters of those continuous phases, so they could not vanish identically. Suppose it moves rows by one, taking the inverse and exchanging coordinates if needed. Vary independent row phases of an arbitrary solution. Each pair of successive rows of its phase matrix $z_{ij}$ must satisfy
$$
 \sum_j \overline{z_{i+1,j}} z_{ij}\omega^{b j}=0
$$
for a fixed $b$. Remove the modulation by multiplying the array by a bilinear chirp. The rows are now pairwise orthogonal. After dephasing the first row and column, each other row is $(1,\omega,\omega^2)$ or its reversal in the last two entries, and they must differ. Thus up to physical local phases the original matrix is a bilinear chirp, hence a logical stabilizer. This handles both lengths.

## 7. Six parties, four charts

For each of the 15 exceptional planes the zero points contain four pairwise disjoint isotropic lines. Taking two as coordinate planes $U,V$, the others are graphs of $J,-J:U\to V$, checked by partner in the program. The pairing of $u$ and $Ju$ is nonzero for every nonzero $u$. Thus in dual bases $J$ is symmetric by isotropy and anisotropic. Diagonalize by congruence over $\mathbb F_3$. The two diagonal entries must be equal, so the graphs can be written with $J=I$ after a possible exchange of signs.

The vertical zeros imply a flat vector with phases $z_a$, $a\in\mathbb F_3^2$. For $u\ne0$, the three conditions from $(u,0),(u,u),(u,-u)$ imply by Fourier inversion
$$
 \sum_{a\cdot u=c} z_{a+u}/z_a=0\qquad(c=0,1,2).
$$
The three terms differ by cube roots, so for $f=z^3$ the ratio $f_{a+u}/f_a$ is constant on each of these lines. Normalize $z_{00}=1$. The horizontal condition gives $f_{ij}=g_i h_j$ with $g_0=h_0=1$. Write $r_i=g_{i+1}/g_i,\ s_j=h_{j+1}/h_j$. The $(1,1)$ condition gives $r_{i+1}/r_i=s_j/s_{j-1}$ for every $i,j$. The common ratio cubes to one by periodicity. The products of the three $r_i$ and of the three $s_j$ equal one, so $r_0,s_0$ also cube to one. It follows that
$$
 f_{ij}=\omega^{u i+v j+w(i^2+j^2)}
$$
for some three residues. The function phases checks the $27\cdot3^8$ lifts. Write each phase as a ninth root with exponent reducing mod 3 to the displayed exponent. On each tested line the three differences agree modulo 3, so distinctness modulo 9 is equivalent to the zero sum. All 108 survivors are quadratic cube-root arrays, checked by enumerating the five nonconstant coefficients. Such arrays are logical stabilizers, since the derivative of a quadratic phase in any direction is affine. This finishes the six-site classification within the stated sector.

## 8. Seven parties, two intersecting lines

The remaining masks contain two lines of zeros with one point $p$ in common. Choose logical coordinates in which $p$ is the first clock. The two lines read as that clock together with, respectively, the clock and shift of the second qutrit. Indeed representatives $a,b$ of the other directions commute with $p$ but not with one another. Normalize their pairing and complete to a symplectic basis. The two joint measurements are uniform. Thus the three rows in the first clock basis have equal norm and, when normalized, are unbiased to the two second-site bases. By the one-qutrit calculation in §6 each row is, up to phase, one of six eigenvectors belonging to the two remaining Pauli directions.

If $p$ is a physical local point, row phases are removable by LU. This handles the seven local-row planes per graph. In each of the 70 covered-row cases the check gives the following condition for **each** remaining direction $d=a+b,a-b$. Among zero points $v$ with $Q(v,p)\ne0$, the ratios $Q(v,d)/Q(v,p)$ run through all three residues. Changing representatives by $p$ only translates the ratios and the two choices cover rescaling. Forced zeros from the support test may be used here, without rotating the state.

Fix a choice of row rays. Two rows must belong to the same eigenbasis $d$. Normalize the row shift to one and select the cyclic edge connecting those two rows. The ratio condition provides a zero operator that maps one of the two rays to the other along that edge, since it prescribes the shift of the $d$ eigenvalue. Its expectation is a sum of three terms, each a fixed coefficient times a successive ratio of row phases. If just two rows are in this basis, the three coefficient moduli, up to normalization, are $1,1/\sqrt3,1/\sqrt3$. If all three are in this basis, the three cyclic differences of eigenvalue labels are either equal or all distinct, since their sum is zero mod 3. The latter case would leave exactly one nonzero term and is impossible. In the former all three moduli are one. In each possible case a closed triangle of fixed positive side lengths has finitely many shapes up to common rotation, including reflection. The product of the phase ratios is one, leaving at most three choices for the common rotation. Thus there are only finitely many solutions up to phase for the selected rays.

The table covers all planes for each representative. The argument permits arbitrary logical pure vectors, including vectors with no further Pauli eigenoperators. Combining the finite cases and the allowed LU rephasings proves finiteness in the stated sectors. An affirmative answer to T5 at six or seven qutrits would still require excluding continuous families with fewer Pauli symmetries in every local basis.
