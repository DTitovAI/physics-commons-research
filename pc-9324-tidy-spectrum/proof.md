# Changing the spectrum by tidy steps on a sphere

## Claim and strategy

The answer to PC-9324 is **no**, already on the two-sphere. There is a $C^1$ diffeomorphism $f$ with an invariant adding machine carrying an ergodic probability $\mu$ with spectrum $(0,0)$. There are $C^1$ diffeomorphisms $h_i$ starting with $h_0=\mathrm{id}$ such that

* $g_i=h_i f h_i^{-1}$ is a tidy perturbation of $g_{i-1}$ with step conjugacy $h_i h_{i-1}^{-1}$,
* $h_i$ and their inverses converge uniformly to a homeomorphism and its inverse, and $g_i$ converges in $C^1$ to a diffeomorphism $g$,
* the spectrum on $h_*\mu$ is $(\lambda,-\lambda)$ with $\lambda\ge (116/128)\log 2$.

This addresses Conjecture 1.1 in [Bonatti, Crovisier and Wilkinson](https://arxiv.org/abs/0804.1416), §1.3.3, using the tidy conditions of Definition 3.1. [Bonatti, Crovisier and Shinohara](https://arxiv.org/abs/1306.6391), Theorem 3, already give a hyperbolic adding-machine measure on a surface. The point here is to realize a change from zero exponents by a convergent sequence of tidy conjugacies. We construct both systems.

We use Euclidean charts on a disk in the sphere, the operator norm, natural logarithms, and chronological lists of matrices with the last factor on the left. First we make derivative lists with trivial return but large half-return. A path of such lists lets us interpolate their **prefix products** very slowly in log radius on round disks. All radii can be chosen after the relevant finite list is known.

## 1. Words and paths

At level $i$ let $W_i=(A_{i,k})_{0\le k<p_i}$ consist of determinant-one real two by two matrices. The total product and the last letter are both $I$. Let $S_i$ denote the product of the first half of the word, $s_i=\|S_i\|$.

Take $p_1=128$, with 63 copies of $D=\operatorname{diag}(2,1/2)$, one identity, 63 copies of $D^{-1}$ and one identity. Replacing 2 by $2^u$ provides a smooth path from the all-identity list to this word for $0\le u\le1$.

Set $M_i=2^{i+3}$ and $p_{i+1}=2M_i p_i$. We deform the $2M_i$ repetitions of $W_i$ into $W_{i+1}$. Write $S_i=U\operatorname{diag}(s_i,s_i^{-1})V^t$ by singular value decomposition. With matrix units $e_{ab}$ set

$$
 z=u\,2^{-i},\qquad E=U(I+z e_{21})U^t,\qquad
 Y=V(I+z e_{12})V^t,\qquad X=S_i^{-1} E S_i .
$$

Make two types of copies, folding each insertion into the indicated letter.

* In a positive copy insert $E$ immediately after the first half (multiply its last letter on the left) and $Y$ after the last letter. Its product is $B=YX$.
* In a negative copy insert $Y^{-1}$ before the first letter (multiply it on the right) and $E^{-1}$ immediately after the first half. Its product is $X^{-1}Y^{-1}=B^{-1}$.

Use $M_i$ positive then $M_i$ negative copies. This is a path from the repeated list, with total product and final letter $I$ throughout. At $u=1$ it gives the new word. Each letter along the path differs from the old letter there by at most $2^{-i}$ times the old norm. Hence all letter norms and inverse norms are bounded by $K=2\exp(\sum_{i\ge1}2^{-i})=2e$, and the successive sup changes are summable.

In $V$ coordinates $X=I+zs_i^2e_{21}$. Thus $\operatorname{tr} B=2+z^2s_i^2$ and the larger eigenvalue is at least $z^2s_i^2/2$. At the endpoint $S_{i+1}=B^{M_i}$. Consequently

$$
 b_i=\frac{2\log s_i}{p_i},\qquad
 b_{i+1}\ge b_i-\frac{(2i+1)\log 2}{p_i}.
$$

Since $p_i\ge128\cdot2^{i-1}$ and $\sum_{i\ge1}(2i+1)2^{1-i}=10$, all $b_i\ge (116/128)\log 2=:b_*>0$.

For the path *to* level $i$ denote the letters by $A_k(u)$ and prefix products by $P_0(u)=I,\ P_{k+1}(u)=A_k(u)P_k(u)$. Suppress $i$ within a single level. We have $P_{p_i-1}(u)=P_{p_i}(u)=I$. For $i>1$, $P_k(0)$ is the preceding endpoint prefix at $k\bmod p_{i-1}$, since complete periods cancel. The prefixes and their derivatives may be very large. No uniform bound on them will be used.

## 2. A nested family for the initial map

We construct disks $D_{i,k}$ of common radius $r_i$ at each level, pairwise disjoint as closed disks, indexed cyclically by $k\bmod p_i$. Each child lies strictly inside the parent with index reduced modulo $p_i$. We may require children to lie in an arbitrarily small concentric open core of each parent, the same relative radius at each parent of a level. These cores will be specified in §3. Radii tend to zero. The map $f$ cycles each family, acting by translations between centers on every disk except possibly the last disk of each cycle. On the intersection $C$ of the nested unions its derivative is $I$.

Here are details for these assertions. In a round open core and for an integer $q\ge 2$, put $q$ small closed disks equally spaced on a concentric circle of half the core radius. There is a smooth diffeomorphism supported inside the core taking these disks to the next by translations, with derivative within $C_0/q$ of $I$ and displacement at most $C_0/q$ times the core radius for a universal $C_0$. Rotate by $2\pi/q$ near the circle and cut the angle off smoothly as a function of normalized radius near the core boundary. Postcompose with rotations by $-2\pi/q$ near each image center cut off inside mutually disjoint neighborhoods of radius less than one third of the center spacing. A radial twist through angle $\theta\chi(r/R)$ has derivative discrepancy bounded by $|\theta|(1+\sup |s\chi'(s)|)$. Each twist is invertible by negating its angle. Make the small disks as tiny as needed within these neighborhoods. The composed map is exactly translational there.

Begin with this construction for $p_1$ disks in a plane chart, extending by the identity, to give $F_1$. Given $F_i$ translational on all level-$i$ disks, place $q=2M_i$ child disks in the chosen core in the same relative positions at each level-$i$ disk. Label them $k+\ell p_i$, $0\le\ell<q$, inside disk $k$. Precompose $F_i$ with the core diffeomorphism just described **only inside the last disk**, sending relative position $\ell$ to $\ell+1$ cyclically. This gives $F_{i+1}$, translational on all child disks. The $C^1$ change is $O(1/q)$, since $F_i$ is translational there. The inverse changes by the same order on the first disk. These changes sum, giving a $C^1$ diffeomorphism $f$. Each later change is inside the last disk of every earlier level, preserving it setwise before application of the earlier map. This proves the claimed cycling and the translations away from the last disk. Since $DF_i=I$ on $C$, also $Df=I$ there.

The address of a point in $C$ identifies $f|_C$ with addition of one on the inverse limit of the cyclic groups of orders $p_i$. Each coherent address gives a unique point by shrinking and nesting. The consistent uniform probabilities give an invariant probability $\mu$. Invariance forces uniform masses on every level, hence uniqueness on $C$ and ergodicity. Both original exponents vanish.

## 3. Prefix interpolation and exact tidy support

Start with $h_0=\mathrm{id}$. Assume $h_{i-1}$ is affine on each disk $D_{i,k}$ with derivative $P_k(0)$, which holds initially and follows at the next stage by the core rule below. Replace it on this disk, with center $c_k$, by

$$
 h_i(c_k+v)=h_{i-1}(c_k)+P_k(u(|v|))v .
$$

Use the same smooth function $u$ on the whole level, zero near and beyond $r_i$, one in an inner core, with $\sup_{r>0}|ru'(r)|\le\eta_i$. A smooth cutoff of $(\log r_i-\log r)/L_i$ constant zero up to $1/4$ and one from $3/4$ works for sufficiently large finite $L_i$. At the center the formula uses the constant inner value. Put all children in that core. This order of choices is possible because the path at level $i$ uses only the words. Choose the child radius small enough also that

$$
 2r_{i+1}<2^{-i},\qquad
 2r_{i+1}\max_{k<p_i}\|P_k(1)\|<2^{-i}.
$$


The derivative in each disk is $Q_k=P_k(u)+R_k$ where $\|R_k\|\le\eta_i\max_{l,u}\|P_l'(u)\|$, by differentiation of the radial parameter. Choose $\eta_i$ so small that all these matrices are invertible with positive determinant and

$$
 \|Q_{k+1}Q_k^{-1}-A_k(u)\|\le 2^{-i}\qquad (0\le k<p_i-1)
$$

whenever the common parameter is $u$ and the errors obey that bound. This follows by compactness for this finite level, using $P_{k+1}P_k^{-1}=A_k$. Thus $h_i$ is a local diffeomorphism agreeing with the old map near each boundary. It is a global diffeomorphism, since a local diffeomorphism of a compact connected sphere onto the sphere is a covering and the sphere is simply connected. It maps each disk onto its former image, by the fixed boundary and collar. In the core it has the required next affine derivative. Its restriction to the first and last disks agrees exactly with the old one since their prefixes are always $I$.

Both $h_i$ and $h_i^{-1}$ are uniformly Cauchy. Their changes are bounded respectively by the largest former image diameter and original diameter at level $i$, which are summable by the radius choices. The limits are mutual inverses by compactness and continuity. Write $h$ for the forward limit.

Put $F=g_{i-1}$, $G=g_i$ and $\phi=h_i h_{i-1}^{-1}$. In the common image disks indexed by $k$, take $X$ to be the union of the interiors for $0\le k<p_i-1$. The map $\phi$ is the identity outside $X$ and on the first disk. Both $F$ and $G$ cycle the disks, taking boundaries to boundaries. Every orbit starting in $\overline X$ reaches the last closed disk outside $\overline X$ in positive time. The exterior of the closed union is invariant. Since $F$ sends the last disk to the first and the boundaries to boundaries, $G=\phi F\phi^{-1}$ agrees with $F$ off $X$. For $x\notin X$ we have $G^m x=\phi F^m x$ for all $m$. If either endpoint is outside $X$, the two endpoints coincide because $\phi$ fixes the complement bijectively. This verifies both return conditions. Also any conjugacy equal to the identity off $X$ is forced along the orbits from their visits there, so this is the prescribed step conjugacy.

## 4. The derivative in the limit

For $k<p_i-1$, the point $c_k+v$ is sent by $f$ to $c_{k+1}+v$, with exactly the same $v$. At $y=h_i(c_k+v)$, $Dg_i(y)=Q_{k+1}Q_k^{-1}$. At this **same image point**, $Dg_{i-1}(y)=A_k(0)$, since the old map is affine throughout that image disk. Thus the difference for $i\ge2$ is bounded by $2^{-i}+K2^{-(i-1)}$. On the last disk the two conjugacies agree there and on its image, so there is no change. The same holds outside the disks. These derivative estimates use one fixed Euclidean chart containing all modified images. The values already converge uniformly by convergence of the conjugacies and inverses. The derivative is uniformly invertible in the limit. Indeed on every updated piece the derivative is within $2^{-i}$ of a letter with smallest singular value at least $1/K$, so beyond finitely many stages there is a common positive lower bound including the unchanged part. This proves $C^1$ convergence to the diffeomorphism $g=hfh^{-1}$.

For $x\in C$ the point is in the affine core on each level. Hence $Dg_i(h_i x)=A_{i,k_i(x)}$, also on the last disk by $Df(x)=I$. Uniform derivative convergence and continuity give

$$
 Dg(hx)=\lim_i A_{i,k_i(x)}=:A(x)
$$

uniformly. In particular $\det A=1$.

## 5. From a half-return to a typical orbit

Fix $n\ge1$. In either half of a sufficiently long word, of length $m=p_i/2\ge2n$, the log norm of the product is $\log s_i$. Indeed the second product is the inverse of the first, with the same norm in $\mathrm{SL}(2,\mathbb R)$. For every starting offset $a=0,\ldots,n-1$, split the half into an initial $a$ letters, successive blocks of length $n$ and a remainder shorter than $n$. Submultiplicativity gives a sum of log block norms at least $\log s_i-2n\log K$. Summing over offsets counts every contained block start once. Blocks crossing the cuts may be added since their log norms are nonnegative. Using both halves and uniform addresses,

$$
 \frac1n\int_C\log\|A_i^{(n)}(x)\|\,d\mu(x)
 \ \ge\ \frac{2\log s_i}{p_i}-\frac{4n\log K}{p_i}.
$$

Here $A_i(x)=A_{i,k_i(x)}$ and the superscript denotes the forward product over $f$. First let $i\to\infty$ for fixed $n$. Every normalized integral for $A$ is at least $b_*$. The subadditive ergodic theorem gives the same lower bound for the almost sure top exponent, since the base is ergodic and the log norms are bounded by $n\log K$. The other exponent is its negative by determinant one. These are precisely the exponents for $h_*\mu$. In contrast, taking long time first at any finite level gives zero for both. This resolves the universal question by a counterexample.
