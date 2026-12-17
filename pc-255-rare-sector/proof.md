# A local ground state with an area law and an exponential PEPS cost at inverse length error

Denis Titov · Independent researcher

## 1. Result

[PC-255](https://openrsi.foundation/openrsi-physics/#commons/p/PC-255) asks first about a unique local ground state with a von Neumann area bound on *every* subset. Its second question adds a uniform spectral gap.

**Theorem.** The answer to (1) is negative. For any fixed spatial dimension $D\ge2$, $J>0$ and $A_0>0$, one can use open cubes, fixed on-site dimension 30 and range two, or dimension 900 and range one. The Hamiltonian is frustration free with bounded interaction strength per site. Its unique ground state obeys the required area bound. Along the even sizes, writing $N=L^D$, the gap is $\Theta(1/(L N^4))$. For some constant $a>0$, even normalized vector error at most $a/\sqrt L$ requires bond dimension $\exp(\Omega(L))$. This includes error $1/L$ for all sufficiently large even $L$.

This disproves the universal implication. No claim about each smaller alphabet is needed. The construction has a closing gap and leaves (2) open under the usual uniformly bounded local strength convention. All logs in entropy estimates are natural.

The idea is to put most of the squared norm on one product word. An amplitude of order $L^{-1/2}$ at the other end of a local history carries a maximally entangled state on a volume's worth of bits. The main work is to enforce a unique history without a nonlocal restriction on the Hilbert space. In particular, an empty right tape need not imply an empty left tape in the local syntax.

## 2. Geometry and syntax

Take $b=1$ or $2$, $M=bN$, $m=M/2-1$, for even $L$. The on-site space is the tensor product of $b$ cells of dimension 30. Order the vertices along a nearest-neighbour Hamilton path visiting the entire left half $x_1\le L/2$ first. Traverse successive slices in alternating directions using the same snake through the other coordinates, then reflect and reverse the first half to obtain the second. Replace each vertex by its $b$ consecutive cells. Leave the last cell fixed by a one-cell projector penalty. The remaining $2m+1$ cells are

$$
 L_m,\ldots,L_1,\quad o,\quad R_1,\ldots,R_m.
$$

The separating plane is immediately after $o$. Both tapes are indexed from the centre outwards. Each cell has a data symbol (blank, bit 0 or bit 1) and a track of ten symbols. Two track symbols mark sites strictly before and strictly after the head in path order. The other eight are the head labels

$$ C,\quad O_L^s,\ B_L^s,\ O_R^s\quad(s=0,1),\qquad B_R . $$

An outward head on tape $i$ is $O_i$, a returning head is $B_i$. Position $j=0$ means $o$, and $j>0$ means cell $i_j$ on the indicated tape. $C$ is confined to $o$.

Use diagonal penalties for violations of the following structural rules.

* Exactly one head occurs on the active path. Calling the passive symbols $p,f$, allow only adjacent track pairs $pp,pH,Hf,ff$ with $H$ a head, forbid $f$ at the start and $p$ at the end, and enforce the location restrictions above.
* The data at $o$ are blank. On each tape the word from the centre out is a run of blanks followed by a run of bits, either run possibly empty. Forbid a bit followed by a blank.
* For a head on a tape at $j>0$, slot $j$ is blank. Thus all slots $1,\ldots,j$ are blank. For an outward head, slot $j+1$ must exist and be blank, also when $j=0$.

On the unused cell we penalize the orthogonal complement of a single fixed basis vector. A tape is full exactly when its first slot is a bit. No count matching or distant bit matching is imposed here.

## 3. Local transitions and additional penalties

Each arrow below acts on a source pattern and its target. Moves update the passive symbols to keep the head unique. Unmentioned data and track entries stay fixed.

1. At $C$ with both first slots blank, branch to $O_L^0(0)$ and $O_L^1(0)$. At $C$ with both tapes full, stop. At $C$ with just one full tape, stop with a penalty.
2. At $O_i^s(j)$ if slot $j+2$ exists and is blank, move to $O_i^s(j+1)$. Otherwise write $s$ in the last blank $j+1$ and turn at the same position into $B_L^s(j)$ for the left tape, or $B_R(j)$ for the right tape.
3. A returning head at $j>0$ walks one cell inward. At $B_L^s(0)$ go to $O_R^s(0)$ if the right first slot is blank. Otherwise stop with a penalty. At $B_R(0)$ go to $C$.
4. Also penalize $O_L^s(0)$ when the right tape is full. Penalize $B_L^s(j)$ if $j=m$ or if the next outer slot $j+1$ is a bit different from $s$. These extra penalties need not stop the arrows.

For locality, an outward walk checks that **both** $j+1,j+2$ are blank. A turn checks the blank $j+1$ and the bit or endpoint beyond it. An inward walk checks that the departing slot is blank. Realize each rule separately for each possible unchanged local context on the required interval. For instance, the branch reads both first slots and $o$, and a turn with $j+2\le m$ reads three successive cells starting at the head. No update reads more than three consecutive cells. The spatial diameter is at most two for $b=1$ and at most one for $b=2$.

When constructing a rule it is enough to enforce the indicated local tests, consistent passive symbols and the fixed site restrictions. In both directions the local replacements preserve the structural subspace. For the inverse outward walk the arrived-at head has a further blank, and for the inverse inward walk the slot entered in reverse must be blank. The inverse turn removes the innermost occupied bit, restoring precisely the last blank. At the centre the inverse crossing to a left return is possible as soon as the right first slot is blank. These checks also show why the return from the right carries no bit. Its inverse turn reads the written bit from the tape. Diagonal penalties inside the structural subspace do not delete a vertex.

## 4. The Hamiltonian

Choose $K\ge 4$ fixed, to be increased for the area bound. Put

$$
 \gamma=(KL)^{-1/2},\qquad \epsilon=\gamma/M.
$$

The weight $\lambda_v$ of a structural word $v$ is 1 at $B_R(m)$, $\gamma$ at $C$ with both tapes full, and $\epsilon$ otherwise. For each arrow $v\to w$ let $a_{vw}=1/\sqrt{d_v}$ where $d_v$ is the number of children (one or two). Write $r=a_{vw}\lambda_w/\lambda_v$. Include the orthogonal projector onto the normalized local vector proportional to

$$ |w_{\rm loc}\rangle-r|v_{\rm loc}\rangle . $$

In particular **both** arrows out of a branch get their own projector. This fixes their relative phase and amplitude. Only the walk out of $B_R(m)$ and the arrival at a full-full $C$ need exceptional weight ratios. The last arrival reads both first slots. Site indices and endpoint rules may be used in selecting a projector. The weight ratio never tests a distant symbol.

Add the diagonal unit penalties above. Every summand is positive. There is a bounded number of patterns and rules through any site, independent of size. If terms on identical supports are combined, rescale the entire sum by a fixed positive factor so that even the combined norms are at most $J$. We work in unscaled units below. The structural subspace reduces the operator by the two-way locality checks. On its orthogonal complement the structural penalties alone sum to at least the identity. This includes the unused last cell.

## 5. Why there is precisely one zero mode

On structural words these arrows form a forest of rooted trees. In detail, a $C$ has the unique predecessor $B_R(0)$. A positive-position outward head comes from the preceding outward walk. At the centre, the right outward head comes from the matching left return and the left outward head from the branch unless the right tape is full. A returning head with a further blank has the unique predecessor one cell farther out. With an occupied next slot its predecessor is a turn, except for a wrong left bit. At the outer end no turn is available. Thus the only roots are penalized words and $B_R(m)$ with arbitrary left data and all right data blank. Every complete excursion from $C$ writes one additional bit on each tape. A partial excursion takes at most $4m+2$ arrows, so there are no cycles and all depths are bounded by $H=8(m+1)^2=2M^2$.

Starting at $B_R(m)$ with a **nonempty** left tape, the positive count difference at $C$ is preserved until the left tape is full and the right one is not. Every resulting leaf is penalized. Starting at the unique completely blank root $v_*$, there is no penalty anywhere in its tree. After the initial $m+1$ arrows to $C$, every excursion with $n$ blanks on each tape takes $4n+1$ arrows. The terminal depth is

$$ T=m+1+\sum_{n=1}^m(4n+1)=2m^2+4m+1\le M^2. $$

Each branch writes the same chosen bit at the two mirror positions. At every depth of this tree the labels and occupied counts are common to all vertices. At the terminal depth every pair of identical bit strings of length $m$ occurs exactly once.

The energy vanishes precisely when all penalized amplitudes vanish and amplitudes obey $f_w=r f_v$ on each arrow. A single penalty kills the whole tree since the ratios are nonzero. On the surviving tree take $f_{v_*}=1$. At each depth the sum of squared amplitudes divided by squared weights is one by the normalization of the branching. Consequently the squared norm is
$$ Z=1+(T-1)\epsilon^2+\gamma^2\le 1+2/(KL). $$
The normalized vector is the unique ground state up to phase. The terminal component has probability $p_*=\gamma^2/Z\ge1/(2KL)$.

## 6. The area bound and the PEPS obstruction

Let $v$ be the smaller number of vertices on either side of an arbitrary nontrivial cut. Then
$$ v\le 2L|\partial X|. $$
Indeed join every ordered pair from the smaller side to the larger by a shortest path changing coordinates in fixed order. A given edge in direction $i$ lies on at most $L^{D+1}$ such paths. The start coordinates before $i$ and end coordinates after $i$ allow $L^{D-1}$ choices and the two $i$ coordinates at most $L^2$. Each of at least $vN/2$ pairs must use a cut edge. Connectivity of the two sides is unnecessary.

The product word at the root has squared overlap $1/Z$ with the state, so the largest eigenvalue of either reduced density matrix is at least $1/Z$. With $\delta=2/(KL)\le1/2$ and binary entropy $h$,
$$ S(\rho_X)\le h(\delta)+\delta v\log(30^b)
 \le h(2/(KL)) + 4\log(30^b)|\partial X|/K. $$
The first inequality maximizes entropy of the remaining eigenvalues for a given total weight at most $\delta$. Choose $K$ with $4\log(30^b)/K\le A_0/2$ and then a fixed size threshold such that $h(2/(KL))\le A_0/2$. Below that threshold and at odd sizes use the unique product ground state of on-site penalties. Trivial cuts have zero entropy.

Project locally on both sides of the middle plane onto full data tapes, the terminal track pattern and the fixed idle cell. This removes every earlier phase, including the last right return. The projected ground vector is
$$ \sqrt{p_*}\,2^{-m/2}\sum_{z\in\{0,1\}^m}|z\rangle_{\rm left}|z\rangle_{\rm right}, $$
suppressing the fixed registers. Its nonzero Schmidt coefficients are equal. A PEPS of bond dimension $\chi$ has rank at most $R=\chi^{L^{D-1}}$ here by expanding all cut bonds. Local projections cannot increase this rank. Projection is contractive, so even allowing any phase, squared vector error is at least
$$ p_* (1-R/2^m)_+. $$
For example, project the left side further off the left Schmidt space of the trial vector. That space captures at most $R$ of the $2^m$ equal eigenvalues. Error $\le1/(2\sqrt{KL})$ therefore forces $R\ge 2^{m-1}$, or
$$ \log\chi \ge (m-1)\log 2/L^{D-1}. $$
This is linear in $L$. It applies to the requested error once $L\ge4K$. The geometry also works on the torus using the same terms with no seam couplings, counting at most twice as many cut edges.

## 7. Matching gap estimates

Here are details ensuring the large multiplicity at the far end produces no exponentially small gap. Work in the structural subspace, let $g_v=f_v/\lambda_v$, and on each tree put
$$ E_{\rm diff}=\sum_{v\to w}|g_w-a_{vw}g_v|^2,\qquad
 E_{\rm pen}=\sum_{\text{penalized }v}|g_v|^2. $$
Count a penalized word only once. The energy on this tree is at least $\epsilon^2(E_{\rm diff}+E_{\rm pen})/2$. For an edge the exact coefficient of its squared difference is
$$ (\lambda_w^{-2}+a_{vw}^2\lambda_v^{-2})^{-1}. $$

The parent-to-children map at any step copies $g_v$ with factors $a_{vw}$ onto disjoint coordinates. It is isometric when there are no premature leaves. Formally pad each leaf by a private single-child chain with the same $g$ until depth $H$. These fictitious edges have zero difference and the extra vertices contribute nothing to the physical norm. At each padded level $d$ the squared Euclidean deviation from exact propagation of the actual root value is at most $d E_{\rm diff}$ by telescoping and Cauchy–Schwarz. At the last padded level, the squared norm is the sum of $|g|^2$ over original leaves.

For a penalized root its squared value is bounded by $E_{\rm pen}$. If all leaves are penalized, the last level and the deviation bound give
$$ |g_{\rm root}|^2\le 2E_{\rm pen}+2H E_{\rm diff}. $$
Thus on a killed tree the unpadded squared norm in the $g$ variables at each level is at most $4E_{\rm pen}+6H E_{\rm diff}$. On the surviving tree subtract the exact zero mode with the same root value. The resulting level norms squared are bounded by $H E_{\rm diff}$.

For any tree the sum of the maximum $\lambda_v^2$ at each **real** level is bounded by $1+\gamma^2+(H+1)\epsilon^2\le 3$. Indeed $B_R(m)$ occurs only at a root, and from a given root all branches have identical head positions and filled counts at a given time. This last fact also holds when a bit penalty occurs, since it does not affect the motion. Hence a full-full $C$ can occur at just one level. Multiplying the preceding estimates by these weights and summing gives squared distance to the ground line at most $36H/\epsilon^2$ times the energy, including the structural complement. This gives the lower gap bound.

For the upper bound take a different root $B_R(m)$ with just one bit at the far left end and empty right tape, for $m\ge2$. It traverses the initial return and $m-1$ cycles, with left blanks $m-1,\ldots,1$ and one more right blank in each cycle. All leaves are penalized at the same depth $t=\Theta(m^2)$. There are no other penalties on this tree since every left turn returns with its own bit and the right tape never fills. Propagate a unit root isometrically in $g$ and multiply level $d$ by $1-d/t$. The physical vector has squared norm at least one from the root and is orthogonal to the ground tree. Every incoming weight along the tree is $\epsilon$ after the root, so the coefficient in the edge energy is at most $\epsilon^2$. The sum of squared differences is $1/t$, with zero penalty cost. This proves the upper bound and the asserted order of the gap.

## 8. Relation to earlier work and limits

* [Eisert, Cramer and Plenio](https://arxiv.org/abs/0808.3773) discuss the distinction between entropy and efficient tensor approximation. [Ge and Eisert, Theorem 8 and corollary](https://arxiv.org/abs/1411.2995) already separate area laws from efficient PEPS for unrestricted state families. The extra requirement here is an explicit **unique local ground state** with the stated precision obstruction.
* Local histories, generating many entangled pairs with a moving control, and adjusting clock probabilities are established techniques. Compare [Irani](https://arxiv.org/abs/0901.1107), [Gottesman and Hastings](https://arxiv.org/abs/0901.1108), [Caha, Landau and Nagaj](https://arxiv.org/abs/1712.07395). The use here is to dilute a large Schmidt sector while retaining its obstruction at the specified global error. The construction includes a direct analysis of the other components and the gap.
* Our [PC-3769 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/2167) motivated isolating many independent labels by a cut projection. No claim from it is needed. The new example has a unique vector rather than a choice of basis inside a degenerate eigenspace.
* The [September square-grid preprint, Theorem 1.1](https://raw.githubusercontent.com/openai/math/main/preprints/Polynomial-PEPS-approximation-of-gapped-square-grid-ground-states-September-24-2026/paper.pdf) assumes a fixed gap. [Cirac and Trivedi](https://arxiv.org/abs/2611.17936) address selected fermion families. Neither is contradicted. We do not increase a gap by exploiting repetitions of an interaction on the same support.

These comparisons concern the stated results, not an assertion of exhaustive priority. The argument above is independent of the cited constructions.
