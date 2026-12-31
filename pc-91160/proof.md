# A sufficient contrast for isotropic Hall sign reversal (partial result)

## 1. Result

Use the [PC-91160 data](https://github.com/OpenRSI-Foundation/physics-commons/issues/10337). On the unit three-torus let $\sigma=1+(k-1)\chi$, with $\chi$ binary. Write $E_*$ for the matrix of the three corrected unit loadings, $J_*=\sigma E_*$ for their currents, $A=\langle J_*\rangle$, $S=\langle\chi\,\operatorname{cof}(E_*)^T\rangle$. The cofactor matrix consists of signed minors. Put $Q(X)=\operatorname{tr}\operatorname{cof}(X)/3$, $h=\operatorname{tr}S/3$, including for anisotropic cells.

The following one-sided limit represents the infimum for **both** tensors scalar. Put
$$
 b_1=\frac{34-33.5276}{33},\qquad b_n=\max(b_{n-1},a_n)\quad(n\ge2).
$$
Then
$$
 \boxed{\displaystyle k_c=33.5276-33\sum_{n=2}^\infty(b_n-b_{n-1}) .} \tag{1}
$$
The rational numbers $a_n$ are given in §§3–4 by finite sums, products and divisions on integers, using constant terms of Laurent polynomials and the rule $x^j\mapsto 1/(j+1)$. The inputs are just $n$ and the displayed constants. In particular the formula requires no cell solutions, texture searches, unknown extremizers or sign decisions about infinite series. The number of operations grows extremely rapidly.

For each fixed witness the high-frequency tail vanishes, which suffices for convergence of the upper approximations. Equation (4) still depends on that tail at finite order. Even with the tail set to zero, its $100/\sqrt n$ term exceeds $2.033\cdot10^{-16}$ until $n$ is about $2.42\cdot10^{35}$. Section 6 gives a conditional perimeter estimate. No lower bound beyond 25 or computable two-sided error estimate follows for general geometries.

The finite result of the present calculation is
$$
                 25\le k_c<33.5276 .
$$
The left side is prior work. [Taylor, version 3, 23 December 2026, Supplement M, `V0.json`](https://raw.githubusercontent.com/DTaylor2027/weak-field-hall-bounds/67c019bb541e05cb58a2c1f9dcd9abf0510c8cbd/Hall_V3.pdf) already reports reversal at $33.08$. The $33.5276$ witness here improves the accepted [Commons bound of $33.533$](https://github.com/OpenRSI-Foundation/physics-commons/issues/15398) by $0.0054$ only. It is above the earlier published example. See also [u9lyfish’s subsequent review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15539#issuecomment-8237391897) for a separate refinement. The positive control at $33.5275$ concerns just this construction.

## 2. Why one trace suffices

All lengths of matrices below use Frobenius norm unless specified otherwise. Potentials are periodic in $H^1$, corrected fields have mean $I$, currents are columnwise divergence-free. The weak equation is coercive. Testing against the potential gives $A=\langle E_*^T\sigma E_*\rangle$, so $A$ is symmetric, $I\le A\le kI$ and
$$
 \|E_*\|_2^2\le 3k,\qquad \|J_*\|_2^2\le3k^2 .
$$
The first matrix bounds follow by minimizing each loading energy and comparing with the constant field.

I use the isotropization argument of Zhang and Cui and of Xie, detailed here to emphasize the difference between closure and exact admissibility. Fix $k$. Work first in the closure of triples $(\langle\chi\rangle,A,S)$. Two children $(A,S),(B,T)$ can be layered in proportions $p,1-p$ with normal $n\ne0$. Set
$$
 Z=\frac{nn^T(B-A)}{n^T((1-p)A+pB)n},\quad F=I+(1-p)Z,\quad G=I-pZ .
$$
The mixture has the averaged fraction and tensors
$$
 pAF+(1-p)BG,\qquad
 p\,\operatorname{cof}(F)^T S+(1-p)\operatorname{cof}(G)^T T. \tag{2}
$$
Indeed the coarse fields have unit mean, jump parallel to $n$ in each column, and $n^TAF=n^TBG$. For integer $n$ take the first slab where $n\cdot x\bmod1<p$. These are compatible gradients and fluxes. Density gives other directions.

Here are the approximation details used twice below. In finitely many polyhedral pieces suppose constant macroscopic loadings $F_i$ are compatible and the limiting currents $A_i F_i$ are solenoidal across the interfaces. In each piece tile finer copies of a fixed approximating cell with loading $F_i$. Add its gradient fluctuations to the coarse field, cutting off the scaled periodic potentials near all interfaces. For the current add the solenoidal fluctuations to the limiting coarse flux, cutting off their scaled skew potentials before differentiating. A mean-zero solenoidal column $j$ is $\partial_b D_{ab}$ with skew $H^1$ potential, by the Fourier coefficients $(\hat j_a m_b-\hat j_b m_a)/(2\pi i |m|^2)$ at $m\ne0$ with repeated $b$ summed in the divergence. At strip width $\delta$, derivatives of cutoffs cost $O(1/(N\delta))$ in $L^2$ for period $1/N$, for fixed precursors. The omitted fluctuation norms have limsup $O(\sqrt\delta)$ by periodic averaging of their squares. This averaging follows by counting whole small cubes and boundary cubes. Thus the trial mismatch $\|J-\sigma E\|_2$ tends to zero, first refining, then shrinking strips, then taking child tensor errors to zero. By testing against the difference of potentials the weak equation gives $\|E-E_*\|_2\le\|J-\sigma E\|_2$. Quadratic minors converge in $L^1$ under such an $L^2$ replacement with bounded norms. Multiplying each child gradient on the right by $F_i$ gives exactly the cofactor order in (2).

Proper rational rotations are allowed by torus coverings $x\mapsto NO^Tx$ with $NO^T$ integral, with the response conjugated by $O$. They are dense in the rotation group by rational approximation in the quaternion parametrization. Diagonalize $A$, then average equally with a half-turn copy about axis 1 and repeat about axis 2. These steps keep $A$ and remove off-diagonal entries of $S$. To exchange any two slots of diagonal pairs, mix with a quarter-turn copy normal to the remaining axis. The coarse fields in (2) are identities. Average slots 1 and 2 equally, mix with the copy swapping 1 and 3 with copy weight $1/3$, then average 2 and 3 equally. This makes both tensors scalar and preserves both traces.

Finally partition the centered unit cube into the 24 Voronoi regions of the orbit of a generic interior point under proper signed permutations. They are permuted freely up to null boundaries. In the piece indexed by $O$ use $\widehat\chi(NO^Tx)$ from a common precursor to the scalar triple. The resulting cell is exactly group invariant, so both tensors are scalar by covariance and uniqueness. The preceding cutoff argument with $F_i=I$ gives convergence to the scalar triple. Thus **any** strictly negative trace gives an actual exactly isotropic witness with $h<0$. Neither pure phase has negative trace. For such a group-invariant witness isotropy persists under contrast change and the weak equation gives
$\|E_*(k')-E_*(k)\|_2\le |k'-k|\,\|E_*(k)\|_2$ for $k,k'\ge1$. Strict reversal thus persists on a neighborhood.

## 3. From a field defect to a polynomial

Fix $n\ge2$ and put $K=(2n+1)^3$. The scalar $t\in[0,1]$ probes the interval
$$
 k=1+33(1-t)v,\qquad 0\le v\le1 .
$$
It is important to scan this entire interval. No monotonicity of the response of a fixed design is needed.

Use real sines and cosines with frequencies $0<|m|_\infty\le n$, keeping the sign with first nonzero entry positive. Phases are $2\pi m\cdot x$. Take an independent real $3\times3$ coefficient for each sine and cosine in each of two arrays. For the first left-project each coefficient by $m m^T/|m|^2$ and add constant $I$ to obtain $E$. For the second use the complementary projections and add a free constant matrix to obtain $J$. These are compatible trial fields. Each free entry before projection is $128(2u_i-1)$. Include $v$ and a further scalar $\lambda$ as two unscaled cube coordinates. The dimension and an envelope are
$$
 d=18K-9+2,\qquad U=10^{12}(d+1)^2,\qquad u\in[0,1]^d.
$$
The truncations of true fields fit because the nonconstant coefficients are bounded by twice the $L^2$ norms in §2, with $k\le34$.

At each point put
$$
 L_i=|J-(1+(k-1)i)E|^2+i\lambda Q(E)+\lambda^2(|E|^2+102),\qquad i=0,1.
$$
Let $G(t,u)=\langle\min(L_0,L_1)\rangle$. This continuous function is used in the proof only. Select phase 1 where $L_1<L_0$. Write $D=\|J-\sigma E\|_2^2$ for this selection. Polarizing the three principal minors gives
$|Q(X)-Q(Y)|\le (|X|+|Y|)|X-Y|$
(each signed product is bounded by Cauchy–Schwarz, or use $6Q(X)=(\operatorname{tr}X)^2-\operatorname{tr}(X^2)$). Thus
$$
 \lambda|\langle\chi Q(E)\rangle-h|
 \le\lambda(\|E\|_2+\sqrt{102})\sqrt D
 \le D+\tfrac12\lambda^2(\|E\|_2^2+102).
$$
It follows that $G\ge\lambda h$. At $k=1$ the exact field is $I$ and $h=\langle\chi\rangle\ge0$, so a strict witness cannot use that endpoint. A strictly negative $G$ certifies reversal, including the exact isotropy requirement by §2. For a true witness one may evaluate the same expression using its own phase choice, giving an upper bound on $G$.

Both $|L_i|$ and their Lipschitz constants in $(t,u)$ for the maximum norm are bounded by $U$. Indeed $E,J$ have pointwise norms at most $130(d+1)$ and Lipschitz constants at most $256d$. For $k$ the corresponding bounds are 34 and 66. Thus the residual norms are at most $4550(d+1)$ with Lipschitz constants below $18000(d+1)$. Squaring and the preceding bound on $Q$ suffice. The same envelope and Lipschitz bound hold for $G$.

For a function $g$ on $[a,b]$ use the polynomial
$$
 B_{m,[a,b]}g(x)=\sum_{j=0}^m g(a+(b-a)j/m){m\choose j} y^j(1-y)^{m-j},\quad y=(x-a)/(b-a).
$$
For 1-Lipschitz $g$ its uniform error is at most $(b-a)/(2\sqrt m)$ by the variance of a binomial proportion. Use $g(x)=x_+=\max(0,x)$, $m=(16nU)^2$, and form
$$
 P(t,u)=\operatorname{CT}\big[L_0-(B_{m,[-2U,2U]}g)(L_0-L_1)\big] .
$$
Here CT replaces each sinusoid by its two Laurent monomials in three formal exponentials and keeps the zero spatial mode. Conjugate terms give rational real coefficients. We have $|P-G|\le1/n$.

## 4. Rational arithmetic for the threshold

Here is the same integration device used in the companion analysis of PC-90172. It is included in full. Set
$$
 r=2nU,\quad R=n r^d,\quad q=16n^2U^2\big(n+(d+1)r\big),\quad
 w=\tfrac12-(P+3/n)/(8U).
$$
Write $\mathcal I$ with a variable subscript for the linear rule taking each monomial in the indicated variables to the product of $1/(j+1)$ for its exponents $j$, leaving other variables untouched. Form
$$
 W=\sum_{j=q/2}^{q}{q\choose j}w^j(1-w)^{q-j},\quad
 Y=\mathcal I_u W,\quad T=1-(1-Y)^R,\quad
 \boxed{a_n=\mathcal I_t T-1/n}.                                         \tag{3}
$$
All arrays in these instructions are finite. $\mathcal I$ integrates exactly over the unit cube. The reason for the three scales in (3) is to separate the error of polynomial approximation, the small volume of a strict witness and the error of integrating a threshold.

In fact $0<w<1$ by the envelope, so all probability polynomials in (3) lie in $[0,1]$. If $G\ge0$, then $w\le1/2-1/(4nU)$ and $W\le1/(nR)$. If $G\le-6/n$, then $w\ge1/2+1/(4nU)$ and $1-W\le1/(nR)$. For either exceptional tail, each probability factor is bounded by $[w(1-w)]^{q/2}$ before the binomial coefficient. Summing gives a bound
$$
 (4w(1-w))^{q/2}\le \exp(-q/(8n^2 U^2))\le 1/(nR)
$$
by $2(n+(d+1)r)\ge 2\log n+d\log r$. Consequently

* If $G(t,\cdot)\ge0$ everywhere, then $T(t)\le RY(t)\le1/n$.
* If $G(t,u)\le-7/n$ anywhere, a cube of max-radius $1/r$ around this point intersects the parameter cube in volume at least $r^{-d}$. There $G\le-6/n$, so $RY\ge n/2$ and $T(t)\ge1-e^{-n/2}\ge1-1/n$.

There is a useful extraction rule. If $a_n>0$ then $\int_{a_n}^1 T\ge1/n$ since $T\le1$. Thus for some rational $t>a_n$ we have $T(t)>1/n$. Find one by testing rational points of this interval in order of denominator. Then $Y(t)>1/(nR)$. Fix coordinates of $u$ successively at rationals for which the remaining polynomial average stays above $1/(nR)$. Continuity and exact integration ensure termination at each coordinate. This gives $W>1/(nR)$, hence $G<0$. This search is only for recovering examples. It does not enter (3).


## 5. Convergence for each fixed witness

Start with the witness in §7. Each positive record $a_n$ gives $k\le34-33t<34-33a_n$ with negative $G$ by §4. Choosing the better phase pointwise and applying §2 gives an admissible cell. One may also approximate the trials' chosen phase on a fine grid using the smaller center cost. The integrals converge by uniform continuity of both costs. Thus $k_c\le34-33b_n$ at every stage. The running records are increasing and bounded by one, so (1) converges absolutely.

For the other direction take **any** cell at $1<k\le34$. Let $\eta$ be the larger of the $L^2$ norms of the discarded Fourier tails of $E_*,J_*$ at order $n$. I claim the following finite obstruction.
$$
 k<34-33(b_n+2/n)\quad\Longrightarrow\quad
 h\ \ge\ -1121\eta-100/\sqrt n.                                           \tag{4}
$$
Indeed if $-h>1121\eta+100/\sqrt n$, fix any $0\le t\le(34-k)/33$ and choose $v$ giving the specified $k$. Truncate the true fields and evaluate the unminimized trial expression with the original $\chi$. The residual norm is at most $35\eta$. The change in the integrated minor is at most $2\sqrt{102}\eta<21\eta$ for positive $\eta$, with equality to zero if $\eta=0$. Therefore
$$
 G\le1225\eta^2+\lambda(h+21\eta)+204\lambda^2.
$$
Take $\lambda=(-h-21\eta)/408$, which lies in $(0,1)$ by $|h|\le102$. The right side is $1225\eta^2-(-h-21\eta)^2/816<-7/n$. Integrating the second conclusion of §4 gives $b_n\ge (34-k)/33-2/n$. This proves (4).

If $k$ is strictly below (1), the premise of (4) holds eventually. For each fixed cell Parseval gives $\eta\to0$, hence $h\ge0$. This excludes all cells below the series. Conversely the seed and the examples for successive records approach the series from above. Each strictly negative trace so obtained can be isotropized and remains negative on a neighborhood of its contrast by §2, so none can lie at the infimum. This proves (1). In particular the lower obstruction uses approximation of each fixed cell, without a uniform exchange of a frequency cutoff and an extremum.

## 6. Interface cost at finite order

This estimate can be skipped for the exact formula. If the indicator has perimeter $V$ on the torus, the tail in (4) satisfies for every integer $l\ge1$
$$
 \eta\le 2(1+K_0)D_0\left[B_0\rho^l+2\cdot24^l(V/n)^{1/4}\right],            \tag{5}
$$
where $K_0=34,D_0=33,B_0=11,\rho=33/35$. In particular one can take $l=\max(1,\lfloor\log n/(8\log24)\rfloor)$ for a bound tending to zero at any fixed perimeter cap.

For details, let $\Pi$ be the columnwise mean-zero gradient projection. Its $L^4$ norm is at most 24. For a unit direction $\theta$ let $T_\theta$ have symbol $-i\operatorname{sign}(\theta\cdot m)$, zero at zero. For real trigonometric $g$ and almost every $\theta$, $(g+iT_\theta g)^4$ has mean $\langle g\rangle^4$ by half-space support. Taking the real part, Jensen and Cauchy–Schwarz give $\|T_\theta g\|_4\le\sqrt6\|g\|_4$. The same estimate holds for any finite real array by taking a scalar product with a standard Gaussian and averaging fourth powers. Split complex coordinates into real pairs. The vector multiplier of symbol $-im/|m|$ is $2\int\theta T_\theta\,d\theta$ with uniform probability on the sphere, by rotational symmetry and mean absolute cosine $1/2$. Its negative contraction with a second copy gives $\Pi$. Both the vector and contraction steps cost at most $2\sqrt6$ by the same directional representation. Density extends these inequalities.

Write $c$ for the local scalar coefficient. Then $|c|\le K_0$, the jump is at most $D_0$, $\|E_*\|_2\le B_0$ and $|1-2c/35|\le\rho<1$. Hence
$$
 E_*=I+\Pi[(1-2c/35)E_*].
$$
The first $l$ terms starting with $I$ have sum of $L^4$ norms at most $2\cdot24^l$, and their $L^2$ remainder is bounded by $B_0\rho^l$. For a translation of length $\le1/n$ the changed set has measure at most $V/n$ by the BV translation inequality (integrate the directional derivative after smoothing and pass to the limit). Hölder thus bounds the $L^2$ norm of $E_*$ on this set by the bracket in (5). Subtract the two field equations and use coercivity to bound the field difference by $D_0$ times that bracket, and the flux difference by $(1+K_0)D_0$ times it. Average the squared differences along each coordinate over $[-1/(2n),1/(2n)]$. A Fourier mode with $|m_j|>n$ receives weight $2(1-\sin(\pi m_j/n)/(\pi m_j/n))>1$ in at least one direction. Sum the three estimates and use $\sqrt3<2$. This proves (5).


## 7. Concrete contrast improvement

This numerical part refines the rotating sequences in [Z. Xie, #15398](https://github.com/OpenRSI-Foundation/physics-commons/issues/15398), [pinned proof](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91160/submission/proof.md) and [original data](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91160/submission/long.json). The threshold series above is independent of the particular architecture except for initialization. One may instead start at zero and use this witness only to justify the upper end 34. To refine a pair of consecutive operations adding the weak phase and a transverse laminate, let $p,q$ be the respective retention factors for the running child. Put
$$
 c=\sqrt{pq},\quad q'=1-(1-q)/(1+c),\quad p'=c/q'.
$$
Two copies of the pair with factors $p',q'$ preserve the total weights of all three ingredients. The old core has weight $c^2$ and the transverse addition has weight $(1+c)(1-q')$. Releasing directions, transverse shares and retention factors independently after each refinement gives more freedom. Three rounds starting from the two 24-step sequences gave the integer data here after floating optimization and rounding. No optimization outcome is assumed in the sign check. The new parameters use the Xie starting topology and its tabulated data, with credit as above.

In [layers.json](layers.json) each row is $[l,r,u,n_x,n_y,n_z]$ for (2), zero based, with $p=u/10^9$. Index $-2$ is the weak phase, $-1$ the better conductor. All other indices refer to earlier rows. Use the final row as root. The file specifies all 1161 operations. [check.py](check.py) evaluates $A$ by (2) in three dimensions, checks normal continuity in intervals and pushes full load matrices down to the leaves. Starting with weight 1 and loading $I$, the children of $(w,L)$ have $(pw,FL)$ and $((1-p)w,GL)$. Sum $wQ(L)$ over conducting leaves. This computes the trace before isotropization by multiplicativity of minors. The interval code rounds outward to integer multiples of $10^{-56}$. [Output](check.txt) gives
$$
\begin{aligned}
286157930705 &\le 10^{20} f\le286157930706,\\
5556059 &\le 10^{23} h(33.5275)\le5556060,\\
-20329405 &\le 10^{23} h(33.5276)\le-20329404.
\end{aligned}
$$
These refer to the limiting layered tensors. The strict signs, the exact symmetry step in §2 and continuity give actual reversal below $33.5276$. There is no asserted minimum feature size.

For context the existing lower estimate follows directly from the Zhang–Cui argument. Let $d_0=k-1$, $m=(1-f)d_0$, $s=\operatorname{tr}A/3$, $a=(s-1)/(fd_0)$ and $b=(1-fa)/(1-f)$. Here $a,b$ are the conditional mean traces divided by three on the two phases. Average cofactor of $E_*$ is $I$ by integration by parts of periodic gradient minors and $H^1$ approximation. Since $|X|^2+2\operatorname{tr}\operatorname{cof}X=(\operatorname{tr}X)^2+|X-X^T|^2/2$, conditional Jensen gives $s+2+2d_0h\ge3(kfa^2+(1-f)b^2)$. Expansion yields
$$
 24m(m+1)h/f\ge (6(m+1)a-m-6)^2+m(24-m).
$$
Thus reversal requires $k>25$.

## Sources and scope

* [Kern and Milton, §3(c)](https://arxiv.org/abs/2509.19513v1) discuss the sign-inverted regime. [Zhang and Cui, proposal and pinned note](https://github.com/DelicateNorman/isotropic-hall-inversion/blob/dffec65f48e4e89f1589e9b866a7abe9578bee49/proof.pdf) give the $25$ obstruction, layering and exact symmetry argument. See also [Taylor, version 3](https://raw.githubusercontent.com/DTaylor2027/weak-field-hall-bounds/67c019bb541e05cb58a2c1f9dcd9abf0510c8cbd/Hall_V3.pdf) for the lower threshold and further comparisons.
* [Y. Ma, #12444](https://github.com/OpenRSI-Foundation/physics-commons/issues/12444) reached $35.1142$ and Xie above reached $33.533$. The pair splitting, new sign certificate, integral threshold formula and finite-frequency estimate are the contributions here. Moment integration and directional-transform estimates build on our earlier [elastic corner calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/15537). The scalar threshold test is shared with the companion work on PC-90172.
