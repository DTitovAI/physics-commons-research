# Charge-flux winding without a macroscopic fraction of displaced eigenstates

## Statement

For the counterexample branch of [PC-5230](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5230) I obtain the following result. There exists **one** translation-invariant, number-conserving spinless fermion interaction of width at most seven, with one orbital per site. For every sufficiently large $L$ set
$$
 N=\lfloor(L-1)/2\rfloor,\qquad a=L-2N\in\{1,2\},\qquad E_L=20.
$$
The ring at zero twist is non-Hermitian. At every real charge twist its spectrum avoids the closed disk of radius $1/2$ about $20$, and the determinant winding is $a$ with positive twist for rightward crossings. The open spectrum is simple. For each fixed $\varepsilon>0$ the fraction of normalized right eigenstates with $|X|\ge\varepsilon$ tends to **zero**. Here $X=\langle D\rangle/(LN)$ and
$$
 D=\sum_{j=1}^L (j-(L+1)/2)n_j .
$$

The proof is an existence argument with a finite-dimensional choice of generic small coefficients. It gives the full negative answer to the implication under the hypotheses as stated. It concerns the charge winding, all eigenstates in the given number sector and a uniform spectral point gap. It imposes no irreducibility hypothesis on the local dynamics. The filling fraction tends to $1/2$. This is a written proof. The two path lemmas in [paths.md](paths.md) and [labels.md](labels.md) are parts of it.

## 1. Fixed interaction

A word on sites denotes its occupation projector. A directed replacement $u\to v$ with coefficient $c$ denotes the matrix unit $c|v\rangle\langle u|$ in the local occupation basis. It has equal numbers of incoming and outgoing particles. For the reciprocal parent include its reverse with conjugate coefficient. **Bias all directed terms**, reverse included, by multiplying their coefficients by $2^d$, where $d=\sum_j j(v_j-u_j)$ on the unwrapped word. Leave the diagonal unchanged.

Use the following base from the ordered-defect construction in [#1657](https://github.com/OpenRSI-Foundation/physics-commons/issues/1657). All words are summed over translates. Let $F$ count $11$ plus $100$, use diagonal $20F$, and include both replacements with reciprocal amplitude one,
$$
 100101\to101001,\qquad 1000101\to1010001 .
$$

Add independent perturbations to the reciprocal parent before biasing. In the following table $x$ is 0 or 1 and $y=1-x$. Use the **same** complex $u$ and $v$ across the rows as indicated. The first column anticipates the encoding in Section 3.

| Encoded move | Input | Output | Parent coefficient |
|---|---|---|---|
| $Vx\to xV$ | $xyxx$ | $xxyx$ | $u$ |
| $Vxx\to xxV$ | $xyxxx$ | $xxxyx$ | $v$ |
| $Vxy\to xyV$ | $xyxxyy$ | $xxyyxy$ | $v$ |
| $VVx\to xVV$ | $xyxyxx$ | $xxyxyx$ | $-v$ |

Add three diagonals with independent real coefficients $\alpha,\beta,\gamma$,
$$
 A=\#0010+\#1101,\quad B=\#1101,\quad C=\#1011.
$$
Finally take a real coefficient $m$ for the six replacements
$$
 w1100\to w1010,\qquad w\in\{0,1\}^3\setminus\{010,101\}.
$$
The unchanged triple is a gate. The eight coordinates are the real and imaginary parts of $u,v$ together with $\alpha,\beta,\gamma,m$. We take their absolute values less than $10^{-6}$. Section 4 selects them once for all sizes.

### Translation and the cut

For clarity, each matrix unit has a direct implementation by a finite list of normal-ordered monomials. On that word create all occupied sites of $v$ in increasing operator order, put the vacuum projector in the middle, then annihilate the occupied sites of $u$ in reverse operator order. In the projector $\prod_i(1-n_i)$ omit sites occupied by $u$ or $v$ since those factors are redundant between the outer operators. Expand and normal order with the fermion signs. All operators at occupied sites of either word remain present. Reanchor **each summand** at its lowest operator offset. The empty-vacuum transition never occurs. The displacement $d$ is common to the expansion and survives reanchoring. Even parity ensures the specified matrix element also in a longer open chain.

On a ring use the ordinary seam charge twist. Conjugation by the diagonal phase $\exp(i\phi\sum_j j n_j/L)$ converts it to $e^{id\phi/L}$ on each directed move, leaving the usual wrapped fermionic signs. A cyclic interval has the specified local untwisted amplitudes up to those signs, by permuting modes into cyclic order. On opening, discard **exactly** monomial translates with an operator outside the interval. Equivalently read the word rules on the infinite extension by zeros, requiring all sites occupied in either input or output to be physical. Indeed an exterior factor $n_i$ deletes that summand, which evaluates the corresponding vacancy projector as one. The reanchoring supplies all surviving translates once. This convention also applies to all diagonal word counts. There are no separate end fields.

## 2. The gap and index survive the perturbations

On the ring let $q=\#11$. Then $\#00=q+a$ by bond counting. The count $\#100$ is the number of zero runs of length at least two. Thus $f=F\ge1$. At the base the two moves exchange a run of two or three zeros with a single zero across a particle. The endpoint ones are unchanged, so $F$ is conserved.

At $f=1$ there are no adjacent ones and a single run of $a+1$ zeros, with every other gap a single zero. Its start distinguishes $L$ configurations. A forward move shifts that start by two, moving one particle left by $a$. For a signed permutation $U$ the block minus the reference in the uniform gauge is
$$
 2^{-a}e^{-ia\phi/L}U+2^a e^{ia\phi/L}U^{-1}.
$$
Reducing the smaller coefficient continuously to zero keeps the gap open by the triangle inequality, and preserves periodicity of the determinant by the seam prescription. The remaining determinant is a nonzero constant times $e^{ia\phi}$. This counts both cycles when $L$ is even.

For $f\ge2$ the off-diagonal absolute row sum of the base is at most $17 f/4$. Each long run permits at most one move in each direction with total magnitude at most $4+1/4$. These blocks have zero winding by contracting their hoppings at fixed diagonal. More precisely for every $|\lambda-20|\le1/2$ the inverse of the base block minus $\lambda$ has maximum-row-sum norm at most
$$
 (2^a-2^{-a}-1/2)^{-1}\le1\quad(f=1),\qquad
 (20(f-1)-17f/4-1/2)^{-1}\le(5f)^{-1}\quad(f\ge2).
$$
These follow by the geometric series about the large signed permutation term or the scalar diagonal.

Every input and every output of every perturbing word contains an equal bond, including the gated replacements. There are $2q+a\le4f$ equal bonds. Any specified word has at most $4f$ translates matching a given row, by fixing one of its equal bonds. The table and gates together have 28 directed words including reverses, with $|d|\le2$. There are four diagonal counts with multiplicity. Thus the perturbation has absolute row sum less than $10^{-2} f$ for the stated parameter box, uniformly in twist. Multiplying it on the left by the block inverse above gives norm less than $10^{-2}$, even though it may mix blocks. Invertibility throughout the disk and winding therefore persist along the straight perturbation homotopy. At zero twist reciprocal matrix elements between neighboring low configurations still have unequal moduli, differing by at least $2^a-2^{-a}-0.02$ for sufficiently large $L$.

## 3. Open sectors of the table

Before biasing, the open matrix is Hermitian. For the simplicity argument temporarily suppress the base and put $m=0$. Adjoin one zero at each end at sites $0,L+1$. In order along the $L+1$ bonds record each equal bond by a label $x_i$ (its bit), $1\le i\le k$. The sum of their signs $2x_i-1$ is $-a-1$, by summing half the spins at either end of each bond. In particular $k\ge1$. Set virtual signs by $x_0=x_{k+1}=0$. Between successive equal bonds, and also in the two end gaps, the number of unequal bonds has the form
$$
 \mathbf 1_{x_i\ne x_{i+1}}+2h_i .
$$
Write each gap as $h_i$ vacancy symbols $V$, leaving the labels intact. With $H=\sum h_i$, the compressed length is $d_0=k+H$. For fixed ordered labels and length, $H$ is fixed. Every weak composition occurs exactly once because filling the indicated unequal bonds reconstructs the original word, with the endpoint bits and total number fixed.

The first row of the table slides one label left by two bonds into the last two unequal bonds of the preceding gap. In symbols it sends a vacancy one step right. The next two rows slide two labels with zero surplus gap between them, with respectively zero and one mandatory intervening unequal bond. The last row slides one label over four unequal bonds. These are precisely the rightward vacancy hops by two, with sign minus when passing another vacancy. They are compositions of two first-row moves. The reverse rules are their inverses.

Here the padding matters. For the rightward one-step vacancy hop the physical pair changed is immediately before and at the left site of the old equal bond. Two available unequal bonds are necessary and sufficient, with the unchanged outer bits allowed at sites $0,L+1$. For two distinct labels moving left, the leftmost changed site is one before the first label and the rightmost is the start of the second label. For one label moving left twice the extrema are three before and at its start. In each case these extremes change occupation, and the word extends just one further site at either end. Hence a surviving hop fits the padded interval and intermediate moves are legal there. Conversely every indicated compressed hop fits this convention. This also explains why summing on the zero extension introduces no spurious end hops.

The nonempty gaps are counted once each by $A$. After the preceding equal bond, the first two intervening bonds must alternate. This gives $0010$ or $1101$, including the virtual $00$ bond at $(-1,0)$ for the initial gap. Reversing the count at a positive label gives $1011$. Thus $B,C$ count the nonempty gaps respectively just after and just before a positive label. A word is frozen ($H=0$) exactly when it contains neither $010$ nor $101$ in the padded word. Then $A=B=C=0$. Otherwise $A\ge1$.

## 4. Generic simplicity, including the frozen words

Fix the length for this argument only. Bring in a real variable $s$ multiplying the entire reciprocal base (both $20F$ and its replacements). Keep the other parameters independent. All matrices in this section are open, before biasing.

**Mobile blocks.** First set $s=m=0$. In each sector with $H>0$, setting the diagonals to zero gives the additive $H$-fermion lift of the uniform first- and second-neighbor hopping matrix on the compressed path. Complex conjugation of the two hopping parameters, if needed for orientation, just changes two parameter signs. The minus sign in the last table row is exactly the exterior-power sign. By [the free-path lemma](paths.md) the sector characteristic polynomial is irreducible even after restoring the three diagonals. By [the order-recovery lemma](labels.md) different mobile sectors have different monic irreducible polynomials. None has an identically zero eigenvalue since $A$ alone is strictly positive there. Over the polynomial parameter field in characteristic zero the mobile product is therefore square-free and coprime to the spectral variable. Except on a proper algebraic set all the mobile eigenvalues together are simple and nonzero. At this specialization the only possible multiple root of the entire matrix is zero on the frozen space.

**Unfreezing.** Let $M$ be the matrix of the six gated replacements and their reverses at unit coefficient. Write $\mathcal F$ for the frozen space and $\mathcal Q$ for its orthogonal complement. On a frozen input a reverse move cannot act. Every movable $1100$ wall has its preceding triple nonalternating, even with zero padding. Its image has an alternating string containing the central $1010$. There is exactly one occurrence of $1010$ in the image on the zero extension. Indeed an alternating stretch through that occurrence can extend by at most one bit at each end since the input had no alternating triple. Any new $1010$ must contain a changed bit and hence belongs to that stretch. The shift by one has opposite initial bit. This proves unique reconstruction, including at the right edge. All images are mobile.

In a frozen word each occupied run has length at least two. If it is followed by a physical zero then the next bit is also zero, possibly the padded zero. The two changed sites are physical. Hence only the word $0^{L-N}1^N$ can have no such move. Thus $M_{\mathcal F\mathcal F}=0$ and the map $J=M_{\mathcal Q\mathcal F}$ has kernel of dimension at most one, by disjoint column supports outside this exceptional word.

**Eliminating persistent multiplicities.** Suppose the full characteristic polynomial over the parameter field had a repeated monic irreducible factor $p(\lambda)$ of positive degree. The factor and quotient by $p^2$ have polynomial coefficients by the monic factor property. All its roots are real at every real parameter choice, since the matrices are Hermitian. At $s=m=0$ every root of $p$ must be zero by the mobile result on a dense set, hence identically by polynomiality.

Now specialize to the one-parameter family $t A+M$ with real $t$. Let $Q(t)$ be the sum of squares of the roots of the specialized $p$, counted with multiplicity. It is a polynomial by Newton identities. Each root is bounded independently of $t$. The bound follows without tracking individual eigenvalue branches. On $tA+bM$ the sum of squares is a nonnegative polynomial in $t,b$, bounded by $\deg(p)(|t|\|A\|+|b|\|M\|)^2$. It must be homogeneous of degree two (or zero identically), by scaling along each ray at both zero and infinity. Its $t^2$ coefficient vanishes by $b=0$, and nonnegativity kills the mixed coefficient. This proves the bound.

For $t\to+\infty$ each bounded eigenvalue tends to zero. The mobile diagonal block
$$
 K_t=t A_{\mathcal Q\mathcal Q}+M_{\mathcal Q\mathcal Q}
$$
has lower bound $t-\|M\|$. For a bounded eigenvalue $\lambda$ elimination gives
$$
 -J^*(K_t-\lambda)^{-1}J f=\lambda f
$$
with $f\ne0$ in $\mathcal F$. The left operator tends to zero in norm. If $\mathcal F$ is empty the earlier specialization already gives simplicity. Thus $Q(t)$ is constant and tends to zero, forcing $p$ to have only zero roots along this family. But for large $t$, $K_t$ is positive definite and the zero eigenspace is isomorphic to $\ker J$, of dimension at most one. This contradicts divisibility by $p^2$.

**One set of coefficients.** The discriminant is consequently a nonzero polynomial. It remains nonzero as a polynomial after $s=1$, since a simple instance with $s\ne0$ can be divided by $s$. Its coefficients are algebraic (the only complex unit needed is $i$). Choose the eight real coordinates inside the stated box algebraically independent over the algebraic numbers. Such a tuple exists by successively avoiding countable algebraic closures. It avoids the discriminants for every sufficiently large length simultaneously. No parameter of the interaction depends on length.

## 5. From a conserved minimum to displacement

In physical order put $S_i=\sum_{j=1}^i (2n_j-1)$, with $S_0=0$ and $S_L=-a$. Use
$$
 b_*=\min(S_0,\ldots,S_L,-a-1).
$$
This minimum is conserved by all open moves. Indeed a rightward $10\to01$ lowers only $S_i$ at the first changed site by two. If the preceding bit is one, the new value already occurs at $i-2$. If the bit after the pair is zero it already occurs at $i+2$, using the terminal padded height if necessary. The first-row moves and the gated replacements and their inverses satisfy this test in their rightward direction. The other rows are two first-row moves. The base moves also decompose into one or two first-row moves, through $1001001$ for the longer replacement. The diagonal is immaterial.

Let $K$ be the actual open parent at the selected coefficients. Opening the biased model gives exactly
$$
 H_{\rm open}=e^{gD}K e^{-gD},\qquad g=\log 2.
$$
Simplicity gives one normalized parent eigenvector per eigenvalue, in a single minimum sector. The corresponding right eigenvector is its normalized tilt and stays in that sector. By summation by parts,
$$
 2D=\frac{L-1}{2} S_L-\sum_{i=1}^{L-1}S_i .
$$
When $b_*\ge-L^{2/3}$ every configuration in that sector has $D\le (L-1)L^{2/3}/2$. Thus its positive normalized displacement is at most $L^{2/3}/(2N)$.

The fraction of eigenstates in exceptional sectors equals their dimension fraction, the uniform probability over $N$-particle words. Generate independent fair signs and condition on their sum being $-a$. This event has probability at least $1/(2(L+1))$ by the central binomial coefficient and adjacent ratio. For large $L$ the extra height $-a-1$ cannot be exceptional. A union bound over physical prefixes and the exponential moment bound $\cosh t\le e^{t^2/2}$ give exceptional fraction at most $2L(L+1)e^{-L^{1/3}/2}$.

The opposite tail needs no conserved upper height. For any parent eigenvector, the mean of $D$ under its normalized tilt of strength $t$ has derivative twice its tilted variance, hence cannot decrease for $0\le t\le g$. A right eigenstate with $X\le-\varepsilon$ therefore came from a parent eigenstate whose mean was already at most $-\varepsilon LN$. By Cauchy-Schwarz and the complete orthonormal parent basis their fraction is at most
$$
 \frac{\operatorname{Tr}(D^2)/\binom LN}{\varepsilon^2 L^2 N^2}
 =\frac{N(L-N)(L+1)}{12\varepsilon^2 L^2N^2}.
$$
The trace is the second moment of the sum of a sample of $N$ centered site positions without replacement. The formula follows from the one- and two-site inclusion probabilities $N/L$ and $N(N-1)/(L(L-1))$.

Both exceptional fractions vanish. This is stronger than a vanishing lower limit. The winding is carried at the base by just $L$ configurations. The perturbations preserve the winding and remove the open degeneracies while retaining only the one-sided control needed for the counting argument.
