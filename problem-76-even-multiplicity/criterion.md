# A sufficient condition for a facet, with an integral spanning certificate

Denis Titov · Independent researcher

Let $P$ be a set of $N+1$ terminals. Use a coordinate for each unordered nontrivial bipartition (split) $C$ of $P$. Equivalently, fix one terminal as purifier and index the coordinates by nonempty subsets of the other $N$ terminals. Put $d=2^N-1$. The entropy of a split of the terminals of an undirected weighted graph is its minimum cut value. We work in the static graph formulation of the holographic entropy cone.

**Proposition.** Suppose $c\in\mathbb Z^d$ satisfies the following three conditions.

1. $c\cdot S\ge0$ on every graph entropy vector.
2. $c\cdot E_{ij}=0$ for all pairs of distinct terminals, where $E_{ij}(C)$ is 1 if $C$ separates $i,j$ and 0 otherwise.
3. $\sum_C c_C=-1$.

Then $c$ defines a facet. In fact the saturating two-terminal graphs and certain saturating one-center stars span a space of rank $d-1$ **over every field**, including $\mathbb F_2$. The three hypotheses do not by themselves assert genuineness. Check separately that all terminal signatures are different after canceling any common terms.

## Proof

A unit edge realizes $E_{ij}$. For a terminal $p$ and a subset $U\subset P\setminus\{p\}$ of size $t\ge2$, let $W(p,U)$ be a star with weight $t-1$ at $p$, unit weights at $U$, and zero elsewhere. Let $B(p,U)$ indicate the splits that separate $p$ from every member of $U$. In each split put $j$ equal to the number of members of $U$ opposite $p$. The minimum cut is $\min(j,2t-1-j)$, equal to $j$ unless $j=t$, in which case it is $j-1$. Thus

$$
W(p,U)=\sum_{u\in U} E_{pu}-B(p,U).
$$

For coefficients $a$ over any field and nonempty $U$ put

$$
H_a(U)=-\sum_{C\text{ splitting }U} a_C .
$$

Splitting means that both sides meet $U$. In particular $H_a$ vanishes on singletons. Its increment on adjoining $p$ is exactly $-a\cdot B(p,U)$. For $|U|=1$ this equals $-a\cdot E_{pu}$. For $|U|\ge2$ and $a$ annihilating all pair vectors it equals $a\cdot W(p,U)$.

First take $a=c$ over the integers. The first two hypotheses make all increments nonnegative, including the zero increments from singletons to pairs. The third gives $H_c(P)=1$. Thus $H_c$ takes only the values 0 and 1. Every zero set can be reduced to a singleton without changing level, and every one set can be enlarged to $P$ without changing level. Each step that stays at the same level and starts at a set of size at least two is witnessed by a saturating star.

Now take $a$ over an arbitrary field annihilating the pair vectors and all these saturating stars. Along the same paths, $H_a$ has zero increments. Therefore $H_a(U)=H_a(P) H_c(U)$ for all nonempty $U$, viewing the integer values on the right in that field. This identity determines $a$. Indeed, with $o$ the purifier,

$$
H_a(U\cup\{o\})-H_a(U)=-\sum_{R\supseteq U} a_R,
\qquad \varnothing\ne U\subseteq P\setminus\{o\}.
$$

Here $R$ is the side of a split away from $o$. Descending on $|U|$ recovers each coefficient, without division. Hence $a=H_a(P)c$, and the annihilator has dimension one since the coefficient sum of $c$ is a unit. Over the reals the entropy cone is full-dimensional by the same inversion using all pairs and stars. This proves the assertion. $\square$

**Integer consequence.** The above set of saturators generates the entire lattice $\{v\in\mathbb Z^d:c\cdot v=0\}$. Indeed $c$ is primitive, so the kernel is a direct summand. A proper sublattice of full rank would lose rank modulo a prime dividing its index. This need not assert that an arbitrary chosen subset of $d-1$ independent stars is a lattice basis.

## Context and scope

The star test is related to region dominance, see Grimaldi, Headrick, Hubeny and Shteyner, [Theorem 5](https://arxiv.org/abs/2601.09987v2). The weight $t-1$ here makes the last deficit exactly one. The extra argument uses both levels of $H_c$ and recovers the annihilator in every characteristic. For the classical families see [Czech, Liu and Yu](https://arxiv.org/abs/2401.13029). No priority claim for the general criterion is needed for the proof.

The proof requires validity separately. Nonnegative star tests alone do not supply a contraction. Without the coefficient sum condition the two-level argument can fail, for instance on the sum of two independent valid inequalities of this type.
