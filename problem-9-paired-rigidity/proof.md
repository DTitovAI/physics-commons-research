# Two finite stabilizer decompositions and a sharp tensor-plane bound

Denis Titov · Independent researcher

## What is proved

Write $F=(1,w)$, where $w=(1+i)/(1+\sqrt3)$. Normalization does not matter. On **unrestricted** stabilizer rank we obtain

$$
 \chi(F^{\otimes 10})\le15,\qquad \chi(F^{\otimes12})\le24,
 \qquad \gamma_F\le\log_2(24)/12=0.38208020839\ldots .
$$

The last bound follows by tensoring the second identity, using at most a constant number of extra terms for a remainder of fewer than 12 sites. These are bounds against the task's literature baseline, without any claim of first discovery.

There is also a **restricted equality**. Fix the consecutive qubit pairs and put
$W=\mathrm{span}\{F^{\otimes2},(F^\perp)^{\otimes2}\}$, $F^\perp=(-\bar w,1)$. Require each individual stabilizer summand to lie in $W^{\otimes n}$ on $2n$ qubits. For $n=1,\ldots,6$ the minimum numbers of terms are

$$
 2,\quad 3,\quad 6,\quad 9,\quad 15,\quad 24.
$$

In this definition the stabilizers are allowed to be entangled across pairs. The constraint on their support will actually force them to factor. Components outside this subspace could cancel in a general decomposition, so the lower bounds do not apply there.

## 1. Small upper-bound witness

In basis order $00,01,10,11$ use
$$
 U_0=(1,0,0,i),\quad U_1=(1,1,1,-1),\quad U_2=(1,i,i,1).
$$
The first is a Bell state with a phase. The second has phase $(-1)^{xy}$ and the third has phase $i^{x+y}(-1)^{xy}$. Thus all are stabilizer rays. They lie in the plane of vectors $(u,v,v,iu-(1+i)v)$, equal to $W$ by direct substitution of $F$ and $F^\perp$.

Let $t=(1-i\sqrt3)/2$, so $t^2=t-1$ and $t^3=-1$. On a two-dimensional coefficient space use the three columns $u_0=(1,0)$, $u_1=(0,1)$, $u_2=(1,1)$ and target $T=(1,t)$. Map the first two columns to $(1-i)U_0$ and $iU_1$. Then $u_2$ maps to $U_2$ and $T$ maps to $r F^{\otimes2}$ with $r=1-i+it$.

For a word $a$ write $u_a=\bigotimes_j u_{a_j}$. The following table means $T^{\otimes5}=\sum_a (x_a+y_at)u_a$.

| word | x | y |
|---|---:|---:|
|00001|1|0|
|00012|1|1|
|00122|0|1|
|01010|0|1|
|02212|-1|0|
|10110|0|-1|
|11022|0|-1|
|11101|1|-1|
|11120|1|-2|
|12220|-1|1|
|20211|-1|0|
|21200|-1|1|
|22002|1|0|
|22121|1|-1|
|22201|-2|1|

For each binary row $h$, sum the table entries having $a_j=h_j$ or $a_j=2$ at every site. The result is $t^{|h|}$. This is a 32-row integer-pair check. The physical coefficients for the unscaled rays $U$ are $(x_a+y_at)(1-i)^{\#0}i^{\#1}/r^5$.

**Sixth site.** Let $X$ be the table. Form $Y$ by shifting its letters modulo three by $(2,1,1,1,1)$. Each single increment multiplies the coefficient by $t^2$ on a pre-increment 0 and by $-t^2$ on a pre-increment 1 or 2. Indeed the linear map taking $u_0,u_1,u_2$ to $u_1,-u_2,-u_0$ has eigenvalue $-t$ on $T$, and $t^2(-t)=1$. Thus $Y$ also represents $T^{\otimes5}$.

Append 0 to the words of $X$ and 1 to those of $Y$, multiplying the latter coefficients by $t$. Where a prefix is shared with equal coefficients, use a single terminal 2 with that coefficient. The merged prefixes are 00001, 02212, 10110, 11022, 21200 and 22121. This leaves $30-6=24$ terms for $T^{\otimes6}$. The physical scaling is as above with $r^6$. No search or lower-bound computation is needed to verify these identities.

## 2. Why the three letters suffice for every summand in the plane

A stabilizer state's density matrix is the average of its signed Pauli stabilizer group. This follows by multiplying the independent commuting $+1$ projectors. Partial trace retains exactly the terms supported on the subsystem. Consequently a two-qubit marginal is the normalized projector of a commuting Pauli subgroup on two qubits. Its rank is $4/|H|$ since only the identity contributes to the trace. Within $W$ the rank cannot be four.

If the rank were two, $W$ would be the eigenspace of a single nonidentity Pauli. No such Pauli stabilizes both $U_0$ and $U_1$ with the same eigenvalue. In fact the signed nonidentity stabilizers of $U_0$ are $ZZ,XY,YX$, and those of $U_1$ are $XZ,ZX,YY$. Hence the marginal is pure and is itself a stabilizer. Purity on each pair implies a product by the Schmidt decomposition.

A stabilizer ray has constant modulus on its nonzero computational entries, with phase ratios in $\{1,-1,i,-i\}$. To see this, the bit flips of the stabilizer group act by translations with these phases. If the support split into several orbits, its restrictions to the separate orbits would be independent fixed vectors, contradicting the rank-one projector. In the plane formula, $u=0$ fails the constant-modulus test and $v=0$ gives $U_0$. Otherwise $v/u=1,i$ give $U_1,U_2$, and $-1,-i$ give a last entry of relative modulus $\sqrt5$. This proves the reduction. The independent finite test in plane.py enumerates all 60 two-qubit stabilizer rays.

## 3. Exhaustion in the three-column dictionary

Let $D_n$ be the minimum for $T^{\otimes n}$ in this dictionary. Duplicate words can be combined, and a minimum support is linearly independent. All matrix entries are rational and the target is over $\mathbb Q(t)$, so no extra independent-support solutions arise from arbitrary complex coefficients.

Contracting a position against a functional killing one of the three letters leaves a nonzero multiple of $T^{\otimes(n-1)}$. Each letter occurs at most $r-D_{n-1}$ times in a cost-$r$ expansion, giving $D_n\ge \lceil3D_{n-1}/2\rceil$. We have $D_1=2$ and $D_2=3$ by the diagonal three-word expansion with coefficients $1-t,-1,t$ on 00, 11, 22 respectively.

Permutations of positions and independent cyclic shifts of letters preserve the problem by Section 1. At three sites translate a word to 000, try all remaining subsets of the 27 words at total size 5 and 6, prune by the letter bounds and identify equivalent sets. Exact elimination gives no size 5 and 13 size-6 classes. Thus $D_3=6$ and the recursion and product give $D_4=9$.

**Four-site census through size 10.** Every size-9 support is balanced at every position, three occurrences per letter. A size-10 representation with nonzero coefficients on distinct words also has independent columns. Otherwise varying along a dependence could delete either of two different words. Both resulting supports would have size 9 by minimality, impossible since exchanging one different word violates balance.

By a shift put a most frequent last letter at 0. It occurs three times for size 9 and four times for size 10. Taking the lower slice leaves precisely six words, all distinct and minimal. Up to symmetry on the other positions, take one of the 13 known classes and its unique coefficients $w$. Try each of the $2^6$ choices of terminal 1 or 2 with coefficients $tw$. Subtract the contributions of the 2s from the upper slice and test the remainder on all independent sets of three or four three-site words for terminal 0. The census yields

| size | classes | supports |
|---:|---:|---:|
|9|4|675|
|10|153|204363|

**Five sites.** The bound is initially 14. At cost 14 or 15 the two most frequent letters each occur at least five times since no letter occurs more than $r-9$. Make these 0 and 1 with the more frequent at 0. For a reversal, swapping the two coordinates at *every* position and complex conjugating preserves the target up to scale, since $t( \bar t,1)=T$. Together with shifts this allows the desired ordering.

The two slices (bottom divided by $t$) therefore have support size 9 or 10 after collecting equal prefixes. To see the ordering needed by the code, when one frequency is six the bottom has size nine. When both are five and the cost is fifteen either ordering can be used, including after collection. At fourteen both sizes must be nine. The census above covers every such representation.

For a prefix with upper and actual lower coefficients $a,b$, one term suffices exactly when one entry is zero or $a=b\ne0$ (ignoring a pair of zeros). Otherwise two are necessary and sufficient. Hence the smallest lift cost for given slices is the sum of the two support sizes minus the number of common, equal, nonzero entries. A minimum expansion must realize this cost.

For comparing weights it is convenient to map $u_j$ to $s_j(1,z^j)$ with $z=-t$, $s=(1,z,-z^2)$. This is linear because $1+z+z^2=0$. It sends $T$ to $(2-t,0)$. Multiply each word coefficient by its product of $s$ values, with no global normalization. In this frame translations simply move the labels and preserve these weights. Thus we may fix the bottom support to a representative and run over *all* top supports. Multiply the bottom weights by $t$ before intersecting. To append 0, 1 or 2 multiply the resulting entry by the corresponding $s_j$.

The bit masks in bounds.py intersect the supports by both prefix and exact weight. If the slice sizes are $l,r$, retain rows with at least $l+r-15$ matches. No lift of cost below 15 occurs. Only the 10/10 case reaches 15. Thus every minimum is balanced at every position (a multiplicity six would have given a size-nine slice). For any fixed last position both projections in a minimum must use ten words, with no coalescence. Consequently all last-site matches force the terminal letter 2, and all remaining prefixes occur in only one slice. This rules out ambiguous two-term choices. The sole resulting multiset of weights is
$$
 \{-1\ (6),\quad -t\ (6),\quad -(1+t)\ (3)\}.
$$
The count in parentheses is the multiplicity. No reversal is needed to classify the balanced case.

**Six sites.** The bound is now 23. At 23 every position would have multiplicities $8,8,7$. Use the sevens for letter 2. Then each slice is minimal of size 15. At least seven weights would have to match after the bottom rotation by $t$. The multiset above and its rotation intersect in only six entries with multiplicity. Thus $D_6\ge24$, attained by Section 1. For larger $n$ the recursion in particular gives $D_n\ge24(3/2)^{n-6}$.

## 4. Verification boundary

Run verify.py for the two upper bounds, plane.py and bounds.py for the restricted lower bounds. The latter uses fraction-free elimination on integer rows with separate constant and $t$ right sides. For the fast residual test on a matrix $A$ of at most four columns it uses $d=\det(A^TA)$ by integer expansion. A proposed adjugate $U$ from floating point is accepted only if $(A^TA)U=dI$ exactly. Singular sets are discarded. The exact residual test is $(dI-AUA^T)v=0$. The small integer arrays have explicit size guards. In particular Gram entries are at most 8, determinants at most $4!\,8^4$, and the final eight-term products have factors below $10^6$, within signed 64-bit range. The elimination itself uses unbounded Python integers.

The official checker tests only the unrestricted upper-bound witnesses. The lower bounds are a separate computer-assisted argument, open to independent replication. They do not establish the exact unrestricted ranks or the optimal asymptotic exponent.
