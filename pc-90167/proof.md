# Balanced 100- and 1,000-block stacks with exact joint tolerance curves

**Denis Titov · PC-90167**

## 1. Result and scope

In the [stated model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90167) each block has length and weight one. The table ends at zero. Only compressive vertical reactions at positive-length overlaps between successive levels or with the table are allowed. We submit exact ordinary stacks for **both** prescribed sizes. The unit-weight instances suffice for the original problem.

| Blocks | Required reach | Nominal reach, rounded down | Guaranteed reach over the entire tolerance region, rounded down |
|---:|---:|---:|---:|
| [100](submission/stack.json) | 4.1801457358228 | 4.184486944159 | 4.180286894159 |
| [1,000](n1000/submission/stack.json) | 9.6 | 9.609035656093 | 9.600435606093 |

The evaluator checked the submitted endpoint forces exactly for [100](check_output.txt) and [1,000](n1000/check_output.txt). The following additional theorem is verified separately.

**Theorem.** Keep the listed levels and nominal centres $x_i$ (add $1/2$ to each left endpoint). Move each block independently by $|u_i|\le a$. For a second, optional tolerance, allow its weight to be $1+d_i$ with $|d_i|\le b<1$, independently of all displacements and other weights. The load always acts at the moved centre. Let $a,b\ge0$. Every realization is a legal static equilibrium with some choice of reactions if and only if

$$
a\le A,\qquad
b\le B(a):=\frac{-\sum_i(x_i+a)}{\sum_i|x_i+a|}. \tag{1}
$$

Here $A$ is $0.00420005$ for 100 and $0.00860005$ for 1,000. At $a_0=0.0042$ and $0.0086$, respectively, $B(a_0)=1/2200$ exactly. With positions fixed, $B(0)$ exceeds $0.00385943$ and $0.00357006$, respectively. Equality in (1) is included. This is a sharp result for **each supplied layout**, allowing unrestricted redistribution of reactions. It makes no claim of global optimality over other layouts or of dynamical stability.

[Qingyun Qian, #2106](https://github.com/OpenRSI-Foundation/physics-commons/issues/2106) and [Numaro.tech, #2430](https://github.com/OpenRSI-Foundation/physics-commons/issues/2430) have larger nominal reaches. In particular #2430 reaches 4.2614162412565 and 9.9801620876574, and its separate robust examples tolerate independent position errors of $1/250$ and $1/120$ while clearing the task. We reuse the levels, contact graphs and nominal total force on each edge of those **robust templates**. We change positions and moments. The certified position radii increase by just over 5% and 3.2%, respectively, at the cost of a smaller reach buffer. The main addition is the **entire sharp joint region**, including the converse for arbitrary reactions. Weight variation is a supplementary stress test. There are no extra point loads.

## 2. Two necessary conditions

Among adjacent pairs in each sorted row, half the minimum free spacing is $A$. At equality blocks may touch side by side. If $a>A$, some permitted inward movement causes overlap. Whatever the internal forces, cancellation gives the net moment of the weights about zero as the moment transmitted to the table. The latter must be nonpositive. The largest possible former moment is

$$
\max \sum_i (1+d_i)(x_i+u_i)
=\sum_i (x_i+a)+b\sum_i |x_i+a| .
$$

All shifts to the right and weights chosen by the sign of $x_i+a$ attain it. Thus (1) is necessary. In general the two tests alone would miss internal failures. We next certify sufficiency here.

## 3. A load and torque rule with correlated errors

Orient an edge $e=(i,j)$ from a block to its support. The bottom block has a single edge to the table. Let $f_e>0,m_e$ be its nominal resultant and first moment, calculated from the two endpoint loads. Let $D_i$ sum the outgoing resultants. At each block,

$$
D_i=1+\sum_{k\to i} f_{ki},\qquad
\sum_{i\to j}m_{ij}=x_i+\sum_{k\to i}m_{ki}.
$$

Process the levels from the top down. Define the nonnegative source fractions

$$
p_{is}=\frac{\mathbf 1_{s=i}+\sum_{k\to i} f_{ki} p_{ks}}{D_i}.
$$

They sum to one. In particular $p_{ii}=1/D_i$ and $p_{ij}=0$ for a lower support $j$. For the actual realization prescribe

$$
f'_e=f_e\left(1+\sum_s p_{is}d_s\right),\qquad
m'_e=m_e+f_e\sum_s p_{is}\left(d_s x_s+(1+d_s)u_s\right). \tag{2}
$$

The recursion gives outgoing minus incoming coefficients $\mathbf 1_{s=i}$ for each source. Thus the net weight and moment are exactly $1+d_i$ and $(1+d_i)(x_i+u_i)$. Every $f'_e$ is positive. This rule routes changes to both quantities, without assuming that a contact initially acts at the centroid of the sources routed through it.

It remains to show $m'_e/f'_e$ lies in the contact. For a block incident to $e$ with index $r$, check the two signs $\sigma=\pm1$ of the side test

$$
\frac{\sigma(m'_e-(x_r+u_r)f'_e)-f'_e/2}{f_e}\le0 .
$$

The exact maximum over the box of the left side for (2) equals

$$
\sigma(m_e/f_e-x_r)-1/2+2a(1-p_{ir})+b\,G_{er\sigma}(a), \tag{3}
$$

$$
G_{er\sigma}(a)=\sum_s p_{is}
\left|\sigma(x_s-x_r)-1/2+2a\mathbf 1_{s\ne r}\right|.
$$

Indeed, at fixed weights the displacement terms are $\sum_s p_{is}(1+d_s)\sigma(u_s-u_r)$. For $s=r$ the term cancels. Set $u_r=-\sigma a$ and all others to $\sigma a$. Maximizing over each $d_s$ now gives (3). A different maximizing vector for each inequality is allowed because the rule itself works for all vectors at once.

The certificate below makes (3) strictly negative on both blocks at every used block contact, and on the bottom block for its table contact. Its left endpoint stays strictly negative. The table's additional upper endpoint is zero, handled by (1) and total moment balance. Thus all used overlaps have positive length even in the equality cases. On an overlap $[l,h]$ the right load $(m'_e-l f'_e)/(h-l)$ and the complementary left load are nonnegative. Newly formed contacts may carry zero. This establishes a valid assignment whenever the side tests hold.

## 4. A finite certificate over the continuous region

Write $S(a)=\sum_i |x_i+a|$, $b_0=1/2200$. The data give $-\sum_i(x_i+a_0)=b_0 S(a_0)$ and $\sum_i(x_i+A)<0$. We have $A<2a_0$ and $|S(a)-S(a_0)|\le n|a-a_0|$. For $0\le a\le a_0$,

$$
B(a)-b_0=\frac{n(a_0-a)+b_0(S(a_0)-S(a))}{S(a)}
 \le K(a_0-a)
$$

where $K=0.82$ or $0.365$, respectively. The program checks $K(S(a_0)-na_0)\ge n(1+b_0)$. For $a_0\le a\le A$ the numerator in this difference is nonpositive. So $b_0+K\max(a_0-a,0)$ bounds all allowed weight errors. Convexity bounds $G(a)$ by $\max(G(0),G(A))$. Substituting these two majorants in (3) gives a piecewise affine expression. Its three node values at $0,a_0,A$ suffice.

[certify.py](certify.py) reads the two submitted certificates without using an optimizer. It checks every nominal balance and computes upper bounds on $p_{is}$ as multiples of $10^{-18}$, rounding the initial fraction and **each** nonnegative incoming term upwards. This induction is valid regardless of depth. Upper bounds are used only in the nonnegative absolute sums. The subtractive term $p_{ir}$ is always exact. All side positions are on a common integer grid for these sums. All other calculations use exact fractions. [The output](certify.txt) checks 686 and 7,446 signed side tests, each at the three nodes. The smallest normalized reserves exceed $0.00000494$ and $0.00000499$, respectively. The worst guaranteed reach is $\max_i x_i+1/2-A$ by translating every block left. This completes the proof.

## 5. Finding the instances

We kept the positive edge totals from the [wide-spacing templates](https://github.com/unnir/pc-90167-overhang/tree/b3aa95d1d65895a40fd37c50f7a705f3bbecab6a/robust). This fixes the fractions $p$. The nominal moment equations and row constraints are linear in centres and contact moments. We first solved a position-only linear program. A fit at a single nonzero displacement radius passed its local certificate but missed the side tests near zero displacement when the weight allowance was raised to the table limit. For the second design we alternated computing the endpoint majorants from current positions with solving linear programs for new positions and moments. We rounded to a rational grid, translated to exact table equality at $(a_0,b_0)$, and assigned the residual moment on each block to its largest outgoing force, processing the top first. The search is heuristic. The final fractions and checks in Sections 2–4 are independent of search convergence.
