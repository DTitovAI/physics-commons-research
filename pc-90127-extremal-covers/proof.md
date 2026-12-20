# Which connected cover moves the first Lee–Yang zero the least?

Denis Titov · Independent researcher · PC-90127 · Partial result

## 1. A sharp comparison for a mixed range of couplings

Use the finite loopless multigraphs of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709). Write
$$
 F_X(t)=\sum_{\sigma\in\{\pm1\}^{V(X)}}\exp\left(\sum_{ij\in E(X)}J_{ij}\sigma_i\sigma_j+
 it\sum_v\lambda_v\sigma_v\right),\qquad t_X=\min\{t>0:F_X(t)=0\}.
$$
Parallel edges have their own labels. The direction $\lambda$ is nonnegative and nonzero, and both couplings and direction pull back to the cover. One can take $\lambda=\mathbf1$ throughout.

Fix a connected spanning graph $C$ with **arbitrary fixed positive** couplings, and a nonempty fixed finite list $E_+$ of additional edges on its vertices. Assume there is a $\delta>0$ such that every nontrivial finite cover of $C$ has first zero at most $t_C-\delta$. This is vacuous for a tree. Put $G=C+E_+$ and $r_e=\tanh J_e$ for $e\in E_+$.

For $m\ge2$ let $G_m(e)$ consist of $m$ identical copies with just edge $e=ab$ rewired, from $a$ on sheet $i$ to $b$ on sheet $i+1$ modulo $m$. This cover is connected.

**Theorem.** There is an $\epsilon>0$ depending on the fixed data, independent of $m$, such that whenever $0<r_e<\epsilon$ for every added edge, for **all** $m\ge2$
$$
 \max_{H\to G\ {\rm connected},\,m\ {\rm sheets}} t_H
       =\max_{e\in E_+} t_{G_m(e)} < t_G. \tag{1}
$$
Only covers isomorphic over $G$ to a maximizing single-edge cycle attain the maximum. No bounds on ratios among the $r_e$ are imposed. In particular among all nontrivial finite covers the largest first zero is attained by a double cover of this type. Disconnected covers have $t_H=t_G$ exactly when trivial.

For any fixed connected graph with cycles, choose **any spanning tree** for $C$. This gives an unconditional result for arbitrary positive tree couplings and all sufficiently small remaining couplings jointly. In particular neither the number of cycles nor the order of the permutation group is restricted. The smallness threshold may depend on the graph. It is not asserted uniform in its size.

For $X$ a connected base define
$$
 A_X=-F_X'(t_X),\quad P_{X,v}(t)=-\partial_{y_v}F_X(y)|_{y=t\lambda},
 \quad b_{X,v}=P_{X,v}(t_X)/A_X,
$$
using independent angles $y$ in place of $t\lambda$. Set $w_e=r_e b_{C,a} b_{C,b}$, $w_*=\min_{E_+}w_e$. The sharp displacement in (1) satisfies
$$
 t_G-\max_{H\ {\rm connected},\,m\ {\rm sheets}}t_H
  = 2\cos\!\left(\frac{\pi}{2m}\right)\sqrt{w_*}
     (1+O(\sqrt{\max_{E_+} r_e})). \tag{2}
$$
The estimate is relative even if $w_*$ is arbitrarily small compared with the largest added strength. Formula (1), not just a leading-order ranking, applies in near ties.

### Inputs and scope

We use Y. Watanabe, [A Covering Conjecture for the First Lee–Yang Zero of the Ferromagnetic Ising Model](https://arxiv.org/abs/2612.02542) (W), in particular Lemmas 2.9, 2.13, 2.15–2.17 and Theorem 2.10. First zeros are monotone nonincreasing under addition of ferromagnetic bonds, disconnected products take the minimum, and on a positively connected graph $A_X$ and every $P_{X,v}(t_X)$ are strictly positive. The simple first zero and its derivatives vary smoothly near the core, also when missing bonds are turned on from zero. This follows directly from the implicit function theorem and positivity on compact subintervals below the first zero. We use these facts only on a fixed number of sites when taking Taylor estimates.

The single-cycle trace method is from W, Proposition 3.5. Matching polynomials occur in W, §9. Here it is the graph of **links between whole copies** that supplies the matching polynomial, at a generally nonzero-coupling background. W, Theorems B and E, cover other gap, weak and strong regimes. In particular this argument does not require a strong spanning tree or small couplings on all its edges. [Zhang and Cui, #2077](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077) obtain comparisons by small-core descent and attachment. Our result concerns arbitrary spanning cores with a uniform gap, including trees, and selects exact extremizers at each degree. This does not resolve Conjecture 1 at arbitrary couplings.

## 2. The single moving label

Let $X=G-e$ and abbreviate $f=F_X$, $P_v=P_{X,v}$ and $D=\sum_\sigma\sigma_a\sigma_b W_X(\sigma;t)$ where $W_X$ is the summand defining $F_X$. Suppress the positive factor $\cosh J_e$ per copy. A transfer matrix has entries
$$
 T_{ss'}=\sum_{\sigma:\,\sigma_a=s}W_X(\sigma;t)(1+r_e\sigma_b s').
$$
It counts the converse orientation, which is equivalent by reversal of sheet order. Its $m$-th power has trace the reduced partition function of $G_m(e)$. Directly,
$$
 {\rm tr}\,T=f+r_eD,\qquad \det T=r_e(fD+P_aP_b).
$$
Indeed the sums of $1$ and $\sigma_b$ at $\sigma_a=s$ are $(f+isP_a)/2$ and $(iP_b+sD)/2$. The plus sign on $P_aP_b$ is essential.

Near $t_X$, $fD+P_aP_b>0$ uniformly as the other added strengths tend to zero. The trace of $T^m$ there equals $2(\det T)^{m/2}$ times the Chebyshev polynomial of degree $m$ at $({\rm tr}\,T)/(2\sqrt{\det T})$. This argument decreases strictly on a fixed small interval about $t_X$, since at zero strength the derivative of $f/\sqrt{fD+P_aP_b}$ at $t_X$ is strictly negative. Before that interval $f$ is uniformly positive and $|\det T|=O(r_e)$, so the two eigenvalues are real with positive sum and unequal magnitudes, the positive one dominant. Thus the first crossing is at $\cos(\pi/(2m))$. Taylor expansion, uniform in this cosine, gives
$$
 t_{G_m(e)}=t_X-2\cos(\pi/(2m))\sqrt{r_e b_{X,a}b_{X,b}}+O(r_e).
 \tag{3}
$$
Also $t_G=t_X+O(r_e)$. Since $b_{X,v}=b_{C,v}+O(\max r_e)$ and the limiting factors are strictly positive, the single-edge gaps satisfy (2) individually with $w_e$ instead of $w_*$. For each label the first zero strictly decreases with $m$ by the crossing description.

## 3. Finite witnesses against multiple moving labels

If $H$ is nontrivial over $C$, delete the added edges. The resulting upper bound $t_C-\delta$ is strictly below every candidate in (3) once all the added strengths are sufficiently small. Otherwise the lifted core gives canonical sheets up to relabeling. Orient each added label once. Its lifts specify a permutation of the sheets. Let $D_0$ consist of the labels with nonidentity permutation. Put
$$
 B=G-D_0,\qquad h=\max_{e\in D_0}w_e,\qquad l=\min_{e\in D_0}w_e.
$$
Connectedness and $m\ge2$ give $D_0\ne\varnothing$. A single moving label has to be an $m$-cycle. Suppose at least two labels move.

The moved arcs of all permutations, with loops omitted and orientation forgotten but **multiplicity kept**, give a connected even multigraph $Y$ on the sheets. Each moving label contributes degree two at each moved sheet. Some vertex has degree at least four, since disjoint supports for the moving labels contradict connectedness. A transposition yields two bonds. Fixed points of moving permutations have no role in $Y$.

Keep the copies of $B$ and any selected submultigraph $Q$ of these bonds. Delete all other bonds from moving labels, including fixed-point bonds. This is an allowed comparison by monotonicity, without requiring the result to be a cover. It suffices to find a zero of the selected component below the first zero of **one** candidate $G_m(e_0)$, where $w_{e_0}=l$ in $D_0$. Smoothness gives
$$
 t_{G_m(e_0)}=t_B-2\cos(\pi/(2m))\sqrt l+O(h+\sqrt l\,\max_{E_+}r_e).
 \tag{4}
$$
Indeed $G-e_0$ differs from $B$ by a subset of the fixed finite list $D_0$ with strengths $O(h)$. Leaving all globally untwisted edges in $B$ avoids an error on an unrelated, possibly much larger scale.

### The local sign test

Suppose $Q$ has $k$ incident vertices and at most five edges. Take $d>0$ with all selected weights $O(d)$, and evaluate at $t=t_B-s\sqrt d$ for bounded $s>0$. Divide the selected component partition function by all the new $\cosh$ factors and by $(A_B\sqrt d)^k$. The result is
$$
 \sum_{M\ {\rm matching\ of}\ Q}(-1)^{|M|}s^{k-2|M|}
           \prod_{j\in M}\frac{w_{e(j)}}{d}+o(1). \tag{5}
$$
The error is uniform as $\max_{E_+}r_e\to0$ for the bounded ratios used below. Expand $\prod_j(1+r_{e(j)}\sigma_{a_j}\sigma_{b_j})$. An untouched copy contributes $A_Bs\sqrt d+O(d)$, a singly touched copy contributes $i P_{B,v}(t_B)+O(\sqrt d)$, and other spin sums stay bounded. A subset of $p$ bonds meeting $v$ copies has order $O(d^{p-v/2})$ after normalization. Only matchings survive. Replacing $b_{B,v}$ by $b_{C,v}$ costs $o(1)$ uniformly. All finite sums have bounded size independent of the original sheet number. A strictly negative sign bounded away from zero in (5) guarantees an earlier zero by positivity at time zero.

* If $h\ge9l$, take one moved bond of weight $h$, $d=h$, $s=5/6$. The sign is that of $s^2-1<0$, and $2\sqrt l\le(2/3)\sqrt h$. This beats (4), including its error.
* Otherwise take $d=l$. Every selected weight divided by $l$ lies in $[1,9]$. If a vertex has degree at least five, take five incident bonds. With $W$ their normalized weight sum the polynomial is $s^{k-2}(s^2-W)$. Take $s^2=9/2$.
* For a degree-four vertex take all four incident bonds. If $m\le3$, take $s^2=7/2$, which is greater than $4\cos^2(\pi/(2m))$ and less than $W$.
* In the remaining case the degree is four, $m\ge4$, and the four incident bonds can be supplemented by a bond not touching the center that meets a neighbor. Otherwise connectedness forces the graph to consist only of these four bonds, with every neighbor of even degree, hence $m\le3$. Let the extra normalized weight be $b$ and let $R$ be the sum of the star weights incident to an endpoint of this bond. Then $R\ge1$. When $k\ge4$ the polynomial is
$$
 s^{k-4}\big[(s^2-W)(s^2-b)-bR\big].
$$
For $k=3$ the same identity for $s>0$ holds after cancellation since $R=W$. Set $s^2=W+1/50$. The bracket is at most $(36+1/50)/50-1<0$, and $s\ge\sqrt{4+1/50}>2$.

In every comparable case the margin over the coefficient in (4) is uniform and its error is $o(\sqrt l)$. Thus every multiple-label competitor is strictly worse. This proves (1), including the characterization. Minimizing the individual positive gaps with uniform relative errors gives (2). The claim for disconnected covers follows by taking the minimum over components.

## 4. Additional cores and iteration

For an inversion-free core in the sense of W, Definition 7.8, the required uniform gap holds. Here is a short direct verification. Choose a site $a$ with $\lambda_a>0$, let $T=t_C$, and erase the entire $a$-fibre angle at time $t$ slightly below $T$. If a connected multisheet cover has first zero above $t$, the erased configuration is in its first region. The lifted response $-\partial_{y_x}\log F$ at a lift $x$ is at least the core's erased response $M(t)$ by inversion-freeness. A different lift $x'$ is reachable from $x$ by a walk of length at most $2|V(C)|-1$ by following a moving fundamental cycle based at $a$ (some generator moves that sheet). Let $p=\min_f\tanh J_f$ on the core. Restoring the angle at $x'$ increases the response at $x$ by at least
$t\lambda_a p^{2|V(C)|-1}$ by the nonnegative derivative series and the zero-field path bound in W, Lemmas 2.19 and 7.1 (equivalently the nonnegative series of §2). Restoring $x$ would require the resulting response strictly below $\cot(t\lambda_a)$ by W, Lemma 7.3. But $M(t)$ tends to $\cot(T\lambda_a)$ by deleting one base angle and restoring it at the zero. The erased point stays interior at $T$ by strict dependence on direction, or is zero. This is a contradiction for $t$ close enough to $T$, uniformly in the cover. A nontrivial disconnected cover contains such a component.

Consequently the theorem applies for example to the cube with arbitrary positive core couplings by [#2077, Theorem 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077), as well as to arbitrary trees. Once a batch has been added within (1), the maximum over double covers supplies a new positive gap, so a further sufficiently weak batch may be added. No claim is made that successive batches can reach prescribed large couplings.
