# Stability of the 512-word alternative and a joint tail and trace-distance gap

Denis Titov · Independent researcher

## 1. What is bounded

Fix any local orthonormal product basis of eight four-level systems. For a normalized pure state let $T$ be the probability outside its 543 most likely basis strings. Let $D$ be the largest of the trace distances $\tfrac12\|\rho_J-I/256\|_1$ over four-site sets $J$. Complementary sets give identical distances.

**Theorem.** In every such basis,
$$
 T+D > 10^{-25}/512 .
$$
Thus the bound applies both to the mass discarded from any exact AME state and to the error of any state with at most 543 coefficients. It also bounds the joint tradeoff without a support assumption. The constant is deliberately conservative. We make no assertion about the existence of an unrestricted AME(8,4) state.

**Classical stability theorem.** Replace $D$ by the largest total variation distance of the four-site marginals from uniform for an arbitrary distribution on eight four-letter sites. If $512(T+D)\le10^{-25}$ then rounding the 543 largest probabilities in units of $1/512$ and zeroing the rest gives a simple orthogonal array of index two and strength four, with 512 words of mutual distance at least three. Every surviving scaled probability is within $1/4000$ of one. The original law is within $1/4000000$ in total variation of the flat array law.

The classical part needs no enumeration of distance-four arrays. The last quantum step uses the finite exclusion of those arrays by Bo Chen, specified in [sources.md](sources.md). The earlier [exact support gap](https://github.com/OpenRSI-Foundation/physics-commons/issues/1025) by itself gives no explicit perturbation radius.

## 2. Truncation and moment inequalities

Write $d=512(T+D)$ and assume $d\le10^{-25}$. Take a set $S$ of exactly 543 largest words, with arbitrary tie breaking and zero padding if necessary. Write $p_x=512\,\Pr(x)$ on $S$. All subsequent masses through Section 6 refer to this restriction. Measurement cannot increase trace distance. Thus for any event on at most four sites the mass differs from the ideal uniform mass by at most $d$. The sum of absolute discrepancies on an entire such marginal is at most $2d$, by the triangle inequality before and after removing the tail.

For a pattern $t$ specifying $s\le4$ symbols put
$$
 m_s=2\cdot4^{4-s},\qquad e_t=\# S_t-m_s .
$$
Here $S_t$ is the set extending $t$. The point test below forces two words per four-site bin at minimum. Hence all excesses are nonnegative integers, add on any one-site refinement, and sum to 31 on each marginal.

We use the polynomials and finite witnesses in [tests.md](tests.md), with the following error allowance. Every listed mass **upper** bound remains valid with $10^6d$ added. To see this, each product of up to four indicator tests is an event. Expand a binomial term of degree $k$ in a count of $n$ successes into $\binom nk$ events. Products with contradictory sites vanish. For the point polynomial use its forward differences at zero as binomial coefficients. The sum of absolute coefficient magnitudes before division is below $10^6$ in every case, as verified in [check.py](check.py). In particular the point cap is $7/5$ plus this allowance. A bin of mass at least $2-d$ needs at least two words. Two words of distance one or two have combined mass at most $46/25+10^6d$.

## 3. Regular words

Call a word regular if some three-site pattern containing it has excess zero. In such a fibre each of the five remaining coordinates gives a perfect matching on eight words. Each edge has mass $2\pm d$ and multiplicity at most two by the distance test. A component has even order at least four. Two components of order four are impossible since each occupies a three-fixed, five-binary box, has mass at least $4-2d$, and the cap is $16/5+10^6d$.

In a connected bipartite case fix a left vertex of mass $r\in[0,2]$. At distance at most seven every mass is within $7d$ of the appropriate alternating value $r$ or $2-r$. For a separating polynomial $H$ of [tests.md](tests.md) the error in the integrated mass is at most $d\sum |c_{a,T,z}|\binom3a$. The error in the alternating fibre contribution is at most $7d\sum_{v\in L\cup R}|H(3,v)|$. All contributions outside that fibre are nonnegative. The sum of these two error coefficients divided by the smaller ideal endpoint slack is at most $63739/4$ across all 37 certificates. This contradicts even the smaller slack. The exact verifier checks coverage of all 2294 normalized shapes. The separate [second enumeration](second.py) checks the underlying finite tests in another order.

An odd cycle has length at most seven. Alternating the edge equations around it bounds the distance of a cycle mass from one by $7d/2$. Propagation along a path of length at most seven shows
$$
 |p_x-1|\le12d\qquad\text{on every regular word.}
$$

## 4. Low excess on pairs forces good rounding

Write $\partial u=\operatorname{dist}(u,\mathbb Z)$. Call a word irregular at the first tolerance if $\partial p_x>1000d$.

**Triple claim.** If a triple of excess one contains such a word, its nonregular words have total mass at least $4-109d$. Indeed remove the regular words from its nine words. For $v$ left, their total is within $109d$ of $v-1$. In any remaining coordinate each symbol mass on these words is within $109d$ of an integer, by subtracting the regular words. If $v\le4$ and any symbol is a singleton, its word is this close to an integer. Delete it and repeat, doubling the error bound at each deletion. Among at most three distinct words one can always isolate a singleton in a single column, counting a sole remaining word as isolated. The last error is at most $8\cdot109d$.

Otherwise four words remain. No column is constant because their total is near three and each symbol mass is at most $2+d$. In each column they split into two pairs of rounded masses one and two. These are the only options by nonnegativity, the cap and total mass. A mass-two pair cannot occur more than twice by the distance test. Thus there are at least three distinct such pairs and they intersect pairwise, since two disjoint pairs would require mass near four. Three pairwise intersecting pairs on four vertices give a star or triangle. For a star the central mass equals half the difference between the sum of the three pair masses and the total. It is within $218d$ of $3/2$, violating the point cap. In a triangle each vertex is within $3\cdot109d/2$ of one by taking signed pair sums and halving. The fourth mass is within $109d+3\cdot109d/2$ of zero by subtracting half the pair sum from the total. This completes the claim.

**Pair claim.** If $e_t\le3$ for a pair, every word there satisfies $\partial p_x\le 3000000d$. Indeed all nonregular words in that pair occupy at most three symbols in each remaining column because each used child triple has positive excess. The ternary box cap is $10+10^6d$. If three symbols in a column contain words irregular at the first tolerance, all three child triples have excess one. The triple claim would require nonregular mass at least $12-327d$, a contradiction.

The words irregular at the first tolerance in this pair therefore fit in a binary box of mass at most $4+10^6d$. The pair has at most 35 words of mass totaling at least $32-d$. Each other word rounds to zero or one with error at most $1000d$, so at least 28 other words are required. The at most seven irregular words have every marginal entry through two more sites within $35001d$ of an integer. Among at most seven distinct words one can isolate one by at most two symbols. Choose the smaller nonempty side of a split in a varying coordinate (one smallest symbol class suffices), leaving at most three, then isolate. Delete that word and double the error budget on the remaining marginal entries. This costs at most $2^6\cdot35001d$ on the last word, proving the claim.

## 5. A projection lemma with errors

For a subset $U\subseteq S$ let $M_t$ be its mass in cell $t$, rounded to the nearest integer. Write $E$ for an upper bound on the sum of distances to integers of all cell masses on **each** projection onto at most four sites, including the empty projection. Take $E<10^{-8}$. The $M_t$ are additive on refinement since parent and children differ in aggregate from their integer roundings by at most $2E$. They are nonnegative. A deletion with sum of individual distances to integers at most $h$ raises the budget to at most $E+h$, by subtracting the individual rounded integers in each cell.

Call a cell on $s$ sites low if $M_t<2^{4-s}$. For any fixed set of $s$ coordinates the sum of $\partial p_x$ over words of $U$ in low cells is at most $C_s E$, with
$$
 C_4=1,\qquad C_s=1+2(8-s)C_{s+1},\qquad
 (C_0,C_1,C_2,C_3,C_4)=(29809,1863,133,11,1).
$$
For $s=4$ the low cells round to zero and we use positivity. For a low parent at level $s$, in every new coordinate at most one child is not low. Hence all but at most one word of that parent occur in some low child among the $8-s$ refinements. For the possible remaining word, subtract the others from the parent. Its distance to an integer is at most the distance for the parent mass plus the sum for the others. Summing over the low parents costs at most $E$ plus twice the total for the covered words. For each added coordinate the relevant children form a subset of all low cells on one fixed projection, so the induction hypothesis bounds their total by $C_{s+1}E$. Overlaps can only increase this upper estimate.

## 6. Combining the slices

Start with $V=\{x\in S:\partial p_x>3000000d\}$. Removing its complement gives
$$
 E_0=(2+543\cdot3000000)d .
$$
Every pair touched by $V$ costs at least four units of excess by Section 4. Call a site-symbol letter large if its rounded $V$-mass is at least eight. It costs at least eight units of excess, since otherwise $V$ would have at most one continuation in each other coordinate and hence at most one word there.

A large letter of excess below 12 confines its $V$-slice to at most two letters in every other coordinate. Its rounded mass is precisely eight by the one-fixed binary cap. Each other coordinate uses exactly two letters of rounded pair mass four apiece by the two-fixed binary cap. In each such pair slice every third coordinate still uses both those available letters with positive rounded mass. Otherwise one triple would carry rounded mass four, contrary to the three-fixed binary cap $16/5+10^6d$.

At most two sites can have three or more large letters. Suppose there are three such sites. Each has precisely three large letters. Its fourth letter costs at most seven, and at most one large letter can cost at least 12 since $12+12+8=32$. On the first site choose a large letter $a$ of cost below 12. In each of the other two sites both letters seen in its slice are large, since rounded pair mass four cannot lie in the fourth letter with at most one word. Choose among them $b,c$ of cost below 12 on their respective sites. The triple $abc$ has positive rounded mass by the preceding paragraph. All three pairs have rounded mass four. The three slices fit together in a single eight-site binary box. Indeed their pairwise intersections use both letters of both slices at every other site, forcing equality of the two alphabets there. At a chosen site the other two slices thus agree and contain the chosen symbol. By inclusion-exclusion the union has mass at least $24-12+1-7E_0$, exceeding $64/5+10^6d$.

Choose six sites with at most two large letters each. Delete from $V$ all words meeting a low one-site cell on these six sites at the original rounding. Call the remainder $W$. The projection lemma gives $E_1=(1+6C_1)E_0$. By the six-site binary cap the rounded total of $W$ is at most 19. Consequently each of the other two sites has at most two letters with rounded $W$-mass at least eight. Delete the low letters there using this new rounding to form $X$, with $E_2=(1+2C_1)E_1$. Now $X$ is binary on all sites. Its total rounds to at most 12. Apply the lemma with $s=0$ to $X$. Since each successive budget increment paid for the sum of individual rounding errors on the deleted words,
$$
 \sum_{x\in S}\partial p_x\le(1+C_0) E_2 < 1/4000 .
$$
Here $E_2=67870872740328266d<10^{-8}$. This bound also covers $d=0$. By the point cap every rounded weight is zero or one. Each four-site bin rounds to total two because the joint error is below $1/2$. Thus there are 512 unit words. Two at distance one or two would violate the corresponding pair bound. The total variation error from the flat array is at most $((1+C_0)E_2+d)/1024<1/4000000$, including the tail. This proves the classical assertion.

## 7. The quantum obstruction survives

Assume the original law comes from the pure state. Scale amplitudes by $\sqrt{512}$. Suppose two unit words differ on a triple, with labels $a,b$ and shared suffix $v$. Work on the **rounded** array. Its $a$-fibre graph is connected and nonbipartite by Section 3 applied to its exact flat law. For a matching edge $v,w$ use the flattening on the triple and that matching coordinate. The two rows for $a,b$ with the shared fourth symbol have inner product of modulus at most $2d$, by the trace norm bound on the scaled marginal. In each row retain just the two entries corresponding to the rounded unit words. Each full row has squared norm at most $2+d$ and its discarded squared norm is at most $2\eta+d$, where $\eta=1/4000$. Thus Cauchy-Schwarz bounds the change in the inner product by
$$
 2\sqrt{(2\eta+d)(2+d)}<7/100.
$$
A single shared retained column would contribute magnitude at least $1-\eta$, impossible. Hence a companion at $v$ forces one at $w$ and connectivity propagates companions throughout. Let $z_v$ be the unit phase of the $a$ amplitude times the conjugate of the $b$ amplitude at suffix $v$. Both retained product magnitudes differ from one by at most $\eta$. Each edge therefore satisfies $|z_v+z_w|<1/10$. Alternating around an odd cycle of length at most seven gives $2<7/10$, impossible.

The rounded array must have distance at least four. Chen's finite exclusion rules it out. This proves the joint inequality. Only this last array exclusion uses that external classification.
