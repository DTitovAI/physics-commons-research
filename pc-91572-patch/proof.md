# Free honeycomb rectangles: an entropy series and a parity-dependent corner term

Denis Titov · Independent researcher · DTitovAI · PC-91572

## 1. Answer and scope

Use the coordinates of the question, with $1\le i\le m$, $1\le j\le n$. Write $Z^\sigma_{m,n}(z)$ for the sum of $z^{|M|}$ over all matchings, including the empty one. All consecutive $j$ edges are present. The edge to $i+1$ starts at $(-1)^{i+j}=\sigma$. The requested count is $Z^+_{m,n}(1)$.

Here is an exact analytic evaluation by an absolutely convergent series. Set

$$
D=14/5,\qquad v=\sqrt{1+D^2z},\quad u=(v-1)/(v+1),\quad c=\log((v+1)/2).
$$

At unit activity the requested answer is
$$
\boxed{ h=\log\frac{\sqrt{221}+5}{10}
 -\sum_{k\ge1}\frac{B_k}{k}
 \left(\frac{\sqrt{221}-5}{\sqrt{221}+5}\right)^k .}
$$
The rational $B_k$ are explicit finite sums over a four-letter alphabet (§2), with $B_1=23/98$ and $B_2=-523/4802$. No matching counts, unknown spectral data or growing-patch limits are inputs. The tail after $K$ is at most $u^{K+1}/((K+1)(1-u))$ at $z=1$, where $0<u<1/2$. This is a series evaluation. I do not claim a finite elementary closed form or an elementary integral.

**Additional result.** Throughout $\Omega=\mathbb C\setminus(-\infty,-25/196]$, take the branches from $z=0$ with $v(0)=1$. There are five explicitly computable analytic coefficients such that
$$
\log Z^\sigma_{m,n}(z)=mn h(z)+n s(z)+m t(z)+d(z)
  +\sigma\,{\bf1}_{2\mid m,\ 2\nmid n}e(z)+R^\sigma_{m,n}(z).
\tag{1}
$$
Here $h(1)=h$. The error per vertex is exponentially small in the shorter side on compact subsets, with explicit bounds below. At unit activity $s,t,d<0$ and $0.28913721\le e\le 0.29694972$. In particular **the two orientations have different order-one terms**. For $m$ even, $n$ odd, their log ratio tends to $2e(1)$ without any aspect-ratio restriction. All other parities give exactly the same partition functions for the two orientations.

**Relation to prior work.** Qian [Q] already gives the bulk path-tree words and Chebyshev expansion using $D^2=8$, with error $2^{-K}/(K+1)$, and discusses an integral encoding. Soga [S] already gives a convergent expansion around the tree answer using generalized loops. I use Qian's bulk approach, with the matching measure background [M]. My contributions here are the smaller spectral bound from runs of turns, the joint boundary and corner formula, a uniform parity comparison and its certified strict sign. I make no claim to the first series or the tightest numerical estimate of the entropy.

## 2. Finite coefficients

Let $T_k(\cos\theta)=\cos(k\theta)$, and write
$$
T_k(1-2t/D^2)=\sum_{\ell=0}^k a_{k\ell}t^\ell.
$$
Start a stack at $(0,0)$ in the unrestricted integer grid with the plus rule. A letter pops the last site (never the root) or pushes one of
$$
(i,j+1),\quad(i,j-1),\quad(i+(-1)^{i+j},j)
$$
from the current top $(i,j)$. Pushing a site already on the stack is forbidden. A site that has been popped can be visited again. Let $\mathcal W_\ell$ be the legal length-$2\ell$ words ending with just the root. Include the empty word.

Compute the two spans $p=i_{\max}-i_{\min}$, $q=j_{\max}-j_{\min}$ over all visited sites of a word, and set $\chi=(-1)^{i_{\min}+j_{\min}}$. Define
$$
(B_k,S_k,H_k,C_k,E_k)=
\sum_{\ell=0}^k a_{k\ell}\sum_{w\in\mathcal W_\ell}
 (1,p,q,pq,\chi\,{\bf1}_{p\ {\rm odd},\ q\ {\rm even}}).
\tag{2}
$$
There are $\ell$ pushes. The used edges form a connected set with at most $\ell$ edges. A simple path in it between the two $i$ extrema cannot use two consecutive $i$ edges, since each vertex has only one such edge. Thus $p\le r_k=\lceil k/2\rceil$ and $q\le k$. The coefficient functions in (1) are
$$
(h,s,t,d,e)=(c,0,0,0,0)+
 \sum_{k\ge1}\frac{u^k}{k}(-B_k,S_k,H_k,-C_k,-E_k).
\tag{3}
$$
Absolute convergence refers to the series over $k$ after taking the finite sums in (2).

## 3. Why the expansion converges at this rate

For a graph $G$ of $N$ sites put $\mu_G(x)=\sum_l(-1)^l M_l x^{N-2l}$, where $M_l$ counts size-$l$ matchings. By marking a free vertex, $\mu'_G=\sum_a\mu_{G-a}$. Splitting at vertex $a$ gives
$$
\mu_G=x\mu_{G-a}-\sum_{b\sim a}\mu_{G-a-b}.
$$
Consequently $\mu_{G-a}/\mu_G$ is the root diagonal of $(xI-A)^{-1}$ on the tree of simple paths from $a$, with adjacency $A$. Indeed its reciprocal is $x$ minus the sum of the corresponding ratios on $G-a$ from the neighbors of $a$. This is exactly the block elimination recursion on the tree, starting with a leaf. These are rational identities. Since $\mu'_G/\mu_G$ is the sum of the diagonals, every zero of $\mu_G$ lies among the tree eigenvalues. Expansion at infinity gives $\sum_{\mu_G(x)=0}x^{2\ell}$, with multiplicity, as the total number of length-$2\ell$ root-return walks over the roots. Such walks are the stack words confined to the patch.

**Tree norm.** Use the usual regular hexagonal embedding. To see the turn restriction directly, label the three edge types by their displacements from a plus-parity endpoint, namely $(1,0),(0,1),(0,-1)$, reversing the first sign for the other graph. At opposite parity all displacements reverse. Give the types a cyclic order. Every step after the first either advances or retreats by one type. Five successive changes with the same sense repeat the first three types in order, with reversed displacements. This closes a hexagon, which is forbidden in a simple path.

Weight the first edge of a tree path by $w_0=0.900$ and each subsequent edge by $w_r$, where $r$ is the current run length of same-sense changes. Use
$$
(w_1,w_2,w_3,w_4)=(0.752,0.714,0.644,0.490),\quad w_5=0
$$
with $w_5$ denoting an absent child. Charge $2|f_P f_Q|\le w|f_P|^2+w^{-1}|f_Q|^2$ to each parent-child pair. The cost per vertex is bounded at the root by $3w_0$, at depth one by $1/w_0+2w_1$, and later by $1/w_r+w_1+w_{r+1}$. All six rational costs are below $14/5$. Thus $\|A\|\le D$, including on the boundary.

The zeros $x$ are now real, in $[-D,D]$, symmetric about zero. The polynomial identity defining $\mu_G$ gives $\log Z_G(z)=\tfrac12\sum_x\log(1+zx^2)$ on $\Omega$. If $\cos\theta=1-2x^2/D^2$, then
$$
1+zx^2=((v+1)/2)^2(1-u e^{i\theta})(1-u e^{-i\theta}).
$$
Since $\Re v>0$, $|u|<1$. Expanding from zero gives
$$
\log Z^\sigma_{m,n}=mn c-\sum_{k\ge1}\frac{u^k}{k}P^\sigma_k(m,n),\qquad
P^\sigma_k=\sum_x T_k(1-2x^2/D^2),\quad |P^\sigma_k|\le mn.
\tag{4}
$$

## 4. The signed placement count

Use the moment identity of §3 to expand $P^\sigma_k$ in words. For one word let $M=(m-p)_+$ and $L=(n-q)_+$. In an untranslated copy the allowed root positions range from $1-i_{\min}$ to $m-i_{\max}$ and likewise for $j$. Among them the number of roots of parity $\sigma$ is
$$
(ML+\sigma\chi {\bf1}_{M,L\ {\rm odd}})/2.
$$
For roots of the opposite parity reflect the pattern in $i$ through its root. This reverses the allowed horizontal direction, and changes $\chi$ by $(-1)^p$. Thus summing the two counts leaves $ML$ and an extra $\sigma\chi$ precisely for $p,M,L$ odd. The words are invariant as a set under reflection in $j$, which changes $\chi$ by $(-1)^q$. All extra terms with $q$ odd cancel. This proves the placement rule also for clipped boxes. In particular the correction can only occur for $m$ even and $n$ odd.

For $m\ge r_k,\ n\ge k$ the positive parts can be dropped, including when a factor is zero. Therefore with $\epsilon={\bf1}_{2\mid m,\ 2\nmid n}$,
$$
P^\sigma_k=mn B_k-n S_k-m H_k+C_k+\sigma\epsilon E_k.
\tag{5}
$$
This step counts each root and walk. There is no division by symmetries of its visited set.

Average the two orientations in (5) and use (4). Dividing by $mn$ and sending both sides of the box to infinity gives $|B_k|\le1$. With $m=r_k$ fixed, dividing by $n$ and sending $n$ to infinity gives $|r_kB_k-S_k|\le r_k$. The other side gives $|kB_k-H_k|\le k$. Evaluate the average at $(r_k,k)$ and use these last two inequalities to get
$$
 |S_k|\le2r_k,\quad |H_k|\le 2k,\quad |C_k|\le4r_k k.
$$
In detail, for the average $A$ at that corner, $C_k=A+r_k k B_k-k(r_k B_k-S_k)-r_k(k B_k-H_k)$. Take half the difference in (5) at the smallest even $m\ge r_k$ and odd $n\ge k$ to see $|E_k|\le(r_k+1)(k+1)$. The cancellations inside each polynomial are essential. These polynomial bounds give locally uniform absolute convergence of (3).

**Remainder.** Put $J=\min(2m,n)$ and $\rho=|u|$. Equality (5) holds through $J$. Subtract (3) from (4) termwise with the multipliers of (1). Then
$$
 |R^\sigma_{m,n}|\le\sum_{k>J}\frac{\rho^k}{k}
 (2mn+2nk+2mk+4k^2+(k+1)^2).
$$
For example after division by $mn$ this is at most $14\sum_{k>J} k\rho^k$. The latter sum without the factor 14 is $\rho^{J+1}((J+1)-J\rho)/(1-\rho)^2$. This proves the bulk limit in the question for all aspect ratios. The *absolute* error in (1) tends to zero for bounded aspect ratios. We need no assertion of the latter for arbitrarily elongated rectangles.

**An aspect-free bound for the ratio.** Even for $k>J$, half the difference of the two $P_k$ is at most $(r_k+1)(k+1)$ in modulus. In the clipped rule above its only inputs besides the words are the two parities and whether $m>p,\ n>q$. If $m>r_k+1$ reduce it to $r_k$ or $r_k+1$ with the same parity. Only the terms with $p$ odd and $m$ even matter, so equality at $p=m_{\rm reduced}$ cannot lose a contributing term. Likewise if $n>k+1$ use $k$ or $k+1$, since only even $q$ and odd $n$ matter. Now apply (4) on the reduced box. Hence
$$
\left|\log Z^+_{m,n}-\log Z^-_{m,n}-2\epsilon e(z)\right|
 \le 4\sum_{k>J}\frac{\rho^k}{k}(k+1)^2 .
$$
For $\epsilon=0$ the left side vanishes identically by the clipped rule. This proves the parity comparison.

## 5. Reproducible sign certificate

The following rational enclosures at $z=1$ are deliberately short. The sign test is their purpose.

| coefficient | lower | upper |
|---|---:|---:|
| $h$ | 0.58169626 | 0.58170441 |
| $s$ | −0.11617109 | −0.11592694 |
| $t$ | −0.20729708 | −0.20705293 |
| $d$ | −0.12917230 | −0.12135979 |
| $e$ | 0.28913721 | 0.29694972 |

Run [check.py](check.py) with Python 3.9+ and assertions enabled. Here is a second way to reproduce the finite arithmetic. Set $K=14$. Only for the sign check, form the matching polynomials for both orientations on $\{7,8\}\times\{14,15\}$ as choices of $(m,n)$. Sweep in increasing $j$ and within it increasing $i$, tracking a bit per $i$ for a previously reserved site. Consume that bit if occupied. Otherwise allow a monomer or reserve an available later neighbor and count one dimer. Dropping degrees above $K$ is exact through $K$.

If $Q_l=(-1)^l M_l$, the coefficients of $-2yQ'(y)/Q(y)$, $Q(y)=\sum_l Q_l y^l$, are the even power sums of the zeros of $\mu$ at positive orders. The order-zero moment is $mn$. Apply the polynomials of §2. Formula (5) recovers $B_k$ from the mixed first difference of orientation averages, $S_k,H_k$ from first differences and $C_k$ by substitution. The $(8,15)$ half-difference gives $E_k$. The script compares all five to direct stack sums through $k=5$ and checks additional small patches including threshold boxes.

Enclose $\sqrt{221}$ by consecutive multiples of $10^{-32}$ using integer square root. For $c$ sum the odd series $2\sum_{j\ {\rm odd}} y^j/j$ through 79 with $y=(\sqrt{221}-5)/(\sqrt{221}+15)$ and remainder at most $2y^{81}/(81(1-y^2))$. For the five series the error bounds in order are $2^{-K}$ times $1/(K+1),2,2,4(K+2),4(K+2)$ by §4 and $u<1/2$. These operations use only rationals and final outward decimal rounding. The proof of (1) and the infinite series do not depend on numerical fitting.

## References

- [Problem proposal, #15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738).
- **[Q]** Qingyun Qian, [#15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854), [word expansion, §§2–3](https://github.com/QingyunQian/OpenProblemHunter/blob/72b6476533f99b97c43a553e3117e7461b3bb17f/problems/statistical/PC-091572-honeycomb-entropy-integral/submission/solution.md).
- **[S]** Yohtaro Soga, [#15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861), [branch-variable expansion](https://github.com/gawakkyu0603-bit/physics/blob/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91572/proof.md).
- **[M]** Miklós Abért, Péter Csikvári and Tamás Hubai, [Matching measure, Benjamini–Schramm convergence and the monomer–dimer free energy](https://arxiv.org/abs/1405.6740).
