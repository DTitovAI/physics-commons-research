# Explicit families, absolute sizes and signed tails

Use the [comparison theorem](proof.md) with $y=r^2$, $p=6$ and $k=5$. All sums over pairs in physical space are unordered. A positive $h$ denotes a contribution to **attraction**, so its Laplace transform is subtracted in $V$. For $H(t)=\int_0^t h(v)\,dv/v$ write $Lh=5H-h$.

Two rules will be used repeatedly. Positive linear combinations preserve $Lh\ge0$. If $Lh\ge0$ and the power bounds of the theorem hold, $H\ge0$ and for $\rho\ge0$
$$
 L(e^{-\rho t}h)(t)=e^{-\rho t}Lh(t)+5\rho\int_0^t e^{-\rho v}H(v)\,dv
 \ \ge\ e^{-\rho t}Lh(t).                                           \tag{8}
$$

## 1. The slow modulated interaction without prescribed pressure

Let $1\le B\le2$, $5/4\le a\le3/2$, $u=1+y$, $\delta=a-1$. Let $b$ be any real measurable function with essential supremum of $|b|$ at most $1/50$. Put
$$
 F_a(y)=u^{-a}[2+\sin(2\log u)]+
    \frac1{\Gamma(a)}\int_0^\infty e^{-ut}t^{a-1}b(t)\,dt .
$$
Then for every $c\ge0$ the potential
$$
 V(r)=r^{-12}-B r^{-6}-c F_a(r^2)                                    \tag{9}
$$
has one attractive well and satisfies all conclusions of the theorem. At $B=2Z_{12}/Z_6$ and $b=0$ this is exactly the uncorrected central profile of [#15269, family §5](https://github.com/DTitovAI/physics-commons-research/blob/510783b67836b3a8a10f4f0dd1456375f33314e5/pc-6135-transport/family.md). The present neighborhood is a ball in a bounded **Laplace density multiplier**. It does not cover the entire weighted real-space $C^2$ ball in that submission. The spacing can vary with $c$ and is independent of $N$.

**Spectral calculation.** The density of $F_a$ is $h=e^{-t}h_0$ where
$$
 h_0(t)=\frac{t^\delta}{\Gamma(a)}
  \left[2+\Im\left(t^{-2i}\frac{\Gamma(a)}{\Gamma(a-2i)}\right)+b(t)\right].
$$
This follows from the gamma integral. For a frequency $\omega$ write $R_a(\omega)=\Gamma(a)/|\Gamma(a-i\omega)|$. The identity
$$ R_a(\omega)^2=\prod_{j=0}^\infty(1+\omega^2/(a+j)^2) $$
follows from Euler's gamma product. We use $R_a(2)<7$ for $a\ge1$ and $R_{3/2}(1)^2<12/5$. Both follow by multiplying through $j=15$ at the smallest allowed $a$ and bounding the remaining product by $\exp(\omega^2/16)\le(1-\omega^2/16)^{-1}$, since $\sum_{j\ge16}(a+j)^{-2}\le 1/16$. See the [rational checks](check.py).

Apply $L$ before damping, and divide by
$$ M_a(t)=\frac{5-\delta}{\delta}\frac{t^\delta}{\Gamma(a)}. $$
The constant contributes 2. Since $L(t^z)=(5/z-1)t^z$ for $\Re z>0$, the size of the oscillatory part is bounded by
$$
 R_a(2)\frac{\delta}{\sqrt{\delta^2+4}}
 \sqrt{1+\frac4{(5-\delta)^2}}\ <\ 7\cdot\frac14\cdot\frac{11}{10}.
$$
The $b$ term costs at most $(5+\delta)/(50(5-\delta))\le11/450$. Thus $Lh_0\ge M_a/20$. By (8), $Lh\ge e^{-t}M_a/20$. This proves (1) without a smallness condition on $c$.

**One well.** Let $g=-F_a$ and $\theta=2\log u$. For $b=0$ one has $g'=u^{-a-1}J$, with $J=2a+a\sin\theta-2\cos\theta$, and $dJ/d\log u=2a\cos\theta+4\sin\theta$. The multiplier changes $g'$ by at most $a u^{-a-1}/50$ and $g''$ by at most $a(a+1)u^{-a-2}/50$. Hence $g'>0$ since $2a-\sqrt{a^2+4}>0.14$. Also $F_a>0$.

For $0<y\le2$ put $w=7u/y-(a+1)\ge8$. The expression
$$
 \frac{u^{a+2}}w\left(\frac7y g'+g''\right)
 \ \ge\ 2a-\sqrt{17/16}\sqrt{a^2+4}-\frac{a}{50}\frac{13}8>0
$$
uses the orthogonality of the two sine-cosine coefficient vectors in $J$ and $dJ/d\log u$. The multiplier loss is bounded using $1+2(a+1)/w\le13/8$. The lower bound is positive already at $a=5/4$ and increases. Therefore
$y^7 \frac{d}{dy}V(\sqrt y)=-6+3By^3+cy^7g'(y)$ increases up to $y=2$, starts negative and is positive at and beyond 2. This proves uniqueness of the well. The potential is eventually negative.

**Size and separation from the earlier class.** At $r=1$, $F_a(1)\ge 2^{-3/2}(2+\sin(2\log2)-1/50)>1$ since $\sin(2\log2)>9/10$. Thus at $c=1$ the added attraction exceeds the magnitude of the original pair energy there. For $B=2$ that distance is the pair minimum of the unperturbed 12–6 potential. No material-specific units are needed for this comparison.

For $y_j=e^{\pi j}-1$, the second derivative of $g$ times $(1+y_j)^{a+2}$ is at least $2+2a-2a^2-a(a+1)/50>0$. The same holds eventually in sign for the full potential when $c>0$. The potential is eventually negative with algebraic decay. A Laplace density nonpositive below one cut and nonnegative above it would instead give negative second derivative eventually. A nonzero negative part on a compact interval strictly below the cut dominates the exponentially smaller positive tail even after multiplication by $t^2$. Mass confined to the cut on the negative side cannot give the algebraic negative tail. Absolute convergence at each positive argument suffices. Corrections decaying with two derivatives at powers $\nu>4$ in $r$ give $O(y^{-2-\nu/2})$ in this test and cannot remove the discrepancy.

**A finite change of spacing.** At $c=1$ and $B_*=2Z_{12}/Z_6\le B\le2$ the stationary spacing in (9) satisfies
$$
                         3/4<d<49/50.                                 \tag{9a}
$$
For $B=B_*$ the unperturbed triangular spacing is exactly 1. This is a change exceeding two percent even if the multiplier varies arbitrarily within the stated ball.

To prove this, set $y_z=d^2|z|^2$. Then
$$
 d e'_V(d)=-6Z_{12}d^{-12}+3B Z_6 d^{-6}+\sum_z' y_z g'(y_z).
$$
At $3/4$ use $Z_6\le10.5$ by the disk estimate in §2, $Z_{12}\ge6$ and $Z_{2a}<28$. The last bound follows by grouping lattice coordinates $i,j$ into rings $m=\max(|i|,|j|,|i+j|)$ with $6m$ sites and squared distance at least $3m^2/4$. Hence $Z_{2a}\le6(4/3)^{3/2}(1+\int_1^\infty t^{-3/2}dt)<28$. Since $J+a/50<6$, the derivative times $d$ is at most $-36d^{-12}+63d^{-6}+168d^{-3}<0$ there.

At $d=49/50$ the first two terms together are at least $-42(d^{-12}-d^{-6})>-6.12$ since $Z_{12}\le6+9\sum_{j\ge3} j^{-5}<7$. In the sum keep only squared norms $1,3,4$, each of multiplicity six. Their phases lie respectively in $[1.33,1.40]$, $[2.70,3.20]$, $[2.70,3.20]$. For the first phase $\sin\theta\ge0.9$ and $\cos\theta\le0.25$. For the latter two $\sin\theta\ge-0.06$ and $\cos\theta\le-0.89$. These follow by expanding about $\pi/2$ and $\pi$ with $3.14<\pi<22/7$. Thus $J-a/50$ is at least $3,4,4$ respectively, and $u^{a+1}$ is at most $6,32,56$. The sum exceeds $6(24/25)(3/6+12/32+16/56)>6.68$. The sign change and uniqueness give (9a). The [exact checks](check.py) bound the logarithms with the series for the inverse hyperbolic tangent.

## 2. The pressure-corrected interaction with the original unit spacing

Use $B=2Z_{12}/Z_6$, $b=0$, $g=-F_a$ from §1. Put $f_0(y)=(1+y)^{-3}$, $\mathcal P(j)=\sum_{z\in\Lambda}'2|z|^2 j'(|z|^2)$ and $C_a=-\mathcal P(g)/\mathcal P(f_0)$. This is the notation of [#15269, family §1](https://github.com/DTitovAI/physics-commons-research/blob/510783b67836b3a8a10f4f0dd1456375f33314e5/pc-6135-transport/family.md) expressed in $y$. For
$$
 V(r)=r^{-12}-B r^{-6}+c[g(y)+C_a f_0(y)],\qquad
                 0\le c\le \frac{B}{2C_a},                             \tag{10}
$$
the theorem holds with $d=1$. In particular **$0\le c\le10^{-3}$ works uniformly** instead of the earlier sufficient $10^{-120}$. Neither number is claimed optimal.

Indeed $1<B<2$ since $Z_{12}>6$, $Z_{12}<Z_6$ and $Z_6\le 6+9\sum_{j\ge3}j^{-2}<12$. There is no triangular squared norm 2 and at most $9j$ points at squared distance $j$ by disjoint half-radius disks. The six nearest neighbors give $-\mathcal P(f_0)\ge36/16$. As $0<J\le11/2$, we have $0<\mathcal P(g)\le11 Z_{2a}$. Each annulus $R\le |z|<2R$ for dyadic $R\ge1$ contains at most $25R^2$ points. Hence $C_a\le(16/36)11\cdot25/(1-2^{-1/2})<500$.

Reserve $B/6$ as the pure $r^{-6}$ coefficient in the comparison theorem. In addition to the term $ch$ of §1 the remaining attractive density is
$$ h_*(t)=\tfrac12 t^2(5B/6-c C_a e^{-t}). $$
It satisfies $Bt^2/6\le h_*(t)\le5Bt^2/12$, so $5\int_0^t h_*(v)\,dv/v\ge5Bt^2/12\ge h_*(t)$. Pressure is zero at one by construction. The remaining attraction at large distances ensures binding. For the shape test the derivative multiplied by $y^7$ has the additional term $-3cC_a y^7/(1+y)^4$. With $x=y/(1+y)$, the derivative of $y^7/(1+y)^4$ is $y^2x^4(7-4x)\le3y^2$. Consequently $3By^3-3cC_a y^7/(1+y)^4$ still increases and is at least $3By^3/2$. This suffices in the same two ranges as in §1.

## 3. Regularized inverse powers

For any $A,B>0$ the one-well family
$$
 V(r)=A r^{-12}-B r^{-6}-\sum_{j=1}^m \frac{c_j}{r^{s_j}+b_j^{s_j}},
 \qquad c_j\ge0,\quad b_j>0,\quad 2<s_j\le4                              \tag{11}
$$
satisfies the theorem. There is **no upper bound** on the finite number of terms or their coefficients. Each added term is bounded at the origin. For $s=4$ the tail has the inverse-fourth-power dependence used, for example, in [Li and Merz's ion-induced dipole model](https://pubmed.ncbi.nlm.nih.gov/24659926/). Formula (11) is an identical-particle planar model with a specified regularization. We do not model charges, solvent or a multicomponent sample.

For $s=4$ use the Laplace density of $1/(y^2+l^2)$, namely $h_l(t)=\sin(lt)/l$ with $l=b^2$. Then $H_l(t)=\operatorname{Si}(lt)/l$ where $\operatorname{Si}(x)=\int_0^x\sin v\,dv/v$. On $(0,\pi]$ the function $\sin v/v$ decreases, hence $\operatorname{Si}(x)\ge\sin x$. For $x\ge\pi$ the first half interval contributes at least 1 by concavity of sine, the second at least $1/\pi$. The subsequent alternating lobes have decreasing absolute integrals and the first negative one has magnitude at most $2/\pi$. Thus $\operatorname{Si}(x)\ge1-1/\pi$ there. This proves $5H_l-h_l>0$ everywhere.

For $2<s<4$, set $\beta=s/4$ and $D=b^s$. Use
$$
 \frac1{z^\beta+D}=\int_0^\infty\frac{m(v)}{z+v}\,dv,\qquad
 m(v)=\frac{\sin(\pi\beta)}\pi
 \frac{v^\beta}{v^{2\beta}+2D v^\beta\cos(\pi\beta)+D^2}.              \tag{12}
$$
For completeness integrate $(\zeta^\beta+D)^{-1}/(\zeta-z)$ around the slit plane with principal branch and $z>0$. There are no zeros of $\zeta^\beta+D$ off the slit. The circular integrals vanish as their radii go to zero and infinity. The lower minus upper boundary values at $-v$ divided by $2\pi i$ give $m(v)$. Taking $z=y^2$ gives a positive mixture of the preceding kernels with $l=\sqrt v$. Since $m(v)\le C_\beta v^{-\beta}$, the absolute density integral is bounded by
$$
 \int_0^\infty m(v)\min(t,v^{-1/2})\,dv
 \le C'_\beta t^{2\beta-1}
$$
by splitting at $t^{-2}$. This uses $\beta>1/2$ and justifies both Laplace and prefix interchanges. The cone inequality follows by integration. To see the single well, the added part of $y^7 \frac{d}{dy}V(\sqrt y)$ is a sum of positive multiples of $y^{6+s/2}/(y^{s/2}+D)^2$, each increasing by logarithmic differentiation. The base term $-6A+3By^3$ increases through zero, and the potential is eventually negative.

An example beyond a single crossing has $A=1,B=1/4,c=1,s=4,b=\sqrt\pi$. The signed Laplace density of the entire interaction is $t^5/120-t^2/8-\sin(\pi t)/\pi$. Its sign is negative near zero, positive at $3/2$, negative at $5/2$ and eventually positive. Laplace uniqueness precludes a different single-crossing measure with the same transform. Indeed exponential weighting at any positive argument makes the measures finite, and the moments under $t\mapsto e^{-t}$ determine them by polynomial approximation. At the original pair minimum $r=\sqrt2$ the change $1/(4+\pi^2)$ exceeds four times the original well depth $1/64$.

## 4. A signed critical tail

For any $A,B>0$ and $c>0$ take
$$
 V(r)=A r^{-12}-B r^{-6}
 -c(1+r^2)^{-3/2}\left[1+\frac43\cos(\log(1+r^2))\right].               \tag{13}
$$
This example has an attractive well and switches sign infinitely often at large separation. No uniqueness of the pair well is claimed. Along intervals of fixed positive phase width around $2\pi j$ the bracket stays positive and the intervals in $r$ have unbounded length, so binding holds. The same is true for opposite signs around $(2j+1)\pi$.

Use §1 with real part, $\delta=1/2$, frequency 1 and constant 1. Before damping the oscillatory term after division by $M_{3/2}$ has squared magnitude at most
$$
 \frac{16}{9}\frac{12}{5}\frac15\frac{85}{81}< (19/20)^2.
$$
Thus $Lh\ge e^{-t} M_{3/2}(t)/20$ for the unit perturbation, again giving (1). This coexists with the counterexample [#15269, Theorem 3](https://github.com/DTitovAI/physics-commons-research/blob/510783b67836b3a8a10f4f0dd1456375f33314e5/pc-6135-transport/proof.md). There the constant part of the distant $r^{-3}$ term is repulsive. The two modulations differ as well. We do not classify tails by mean alone.

## 5. Lower bounds at the same slow exponent

In (9), (10) and (13) with $c>0$, apply (6) of the [comparison theorem](proof.md) at $\alpha=a$ or $3/2$. For $0<t\le1$ the bound is at least $(c/60)M_\alpha(t)$. For $t\ge1$ the reserved $B/6$ part alone gives $L g(t)\ge B t^2/8$ for the total density $g$, as all remaining terms obey (1). Thus one may use
$$
 \eta=\min\left\{c/60,\ B\Gamma(\alpha)(\alpha-1)/(8(6-\alpha))\right\}.
$$
In (11) take the smallest active exponent $s$ if there is any added attraction. For the corresponding density $h_s$ one has $h_s(t)\sim t^{s/2-1}/\Gamma(s/2)$ at zero. For $s=4$ this follows from the sine. In (12), substitute $v=w/t^2$ and divide the density integral by $t^{2\beta-1}$. Dominated convergence applies with integrable majorant $C w^{-\beta}\min(1,w^{-1/2})$. The limiting constant is $1/\Gamma(2\beta)$ by the same identity with $D=0$ and the gamma integral (the inner circular integral now costs $O(r^{1-\beta})$). Hence $Lh_s/M_{s/2}\to1$. Above any positive cutoff the $B r^{-6}$ term gives a strictly positive lower bound for the ratio to $M_{s/2}$. This proves (6) for some $\eta>0$. Consequently the matching excess orders (7) hold for all these examples, including $\sqrt N\log N$ for (13). With no perturbation use the original 12–6 bound.
