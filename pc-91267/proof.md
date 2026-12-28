# Negative energy from two-frequency intensities without a crossing bound

## 1. Claim and strategy

**Theorem.** In [PC-91267](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91267), the answer is **yes**. For any two real smooth compactly supported $f,\widetilde f$ with $1+f',1+\widetilde f'>0$, identical intensities on the positive frequency quadrant imply $N_f=N_{\widetilde f}$, where
$$
 F_f=-\frac1{24\pi}\left(\frac{f'''}{1+f'}-\frac{3(f'')^2}{2(1+f')^2}\right),
 \qquad N_f=\int (-F_f)_+\,du .
$$
This is a uniqueness statement with exact data. Neither phase reconstruction nor stability under measurement errors is asserted.

We use the direction separation of [Zhang and Cui](https://github.com/DelicateNorman/mirror-flux-without-phase/blob/8380ea26cc2b38c929058cc7cd112d8ae200e705/proof.md) and the extremal-pair idea also present in [#12356](https://github.com/OpenRSI-Foundation/physics-commons/issues/12356). The new step is to keep the derivative of each inverse slope as a coordinate. A moving linear ordering of these two coordinates forces the projected weights, except when all logarithmic derivatives coincide. In that exception a short-increment identity gives exactly the missing observable. We give all details because phase retrieval for arbitrary finite weighted lists would be a different question.

## 2. Three coordinates and the observable

Put $g=f'$. Use a common nonzero regular value $y$ of the two velocities. On each local branch $g(u_j(y))=y$ set
$$
 \sigma_j=\operatorname{sgn}g'(u_j),\quad
 a_j=1/|g'(u_j)|,\quad \dot a_j=d a_j/dy,\quad q_j=\dot a_j/a_j .
$$
Thus $du_j/dy=\sigma_j a_j$, $g''(u_j)=-\dot a_j/a_j^3$. An occupied level has both directions, since $g$ is zero outside a compact set. Each such regular fiber is finite by compactness and isolation. The implicit function theorem and compactness give a neighborhood with a fixed finite list for each motion, possibly empty. Use a countable cover and discard the critical values by Sard's theorem.

We impose two further almost-everywhere conventions on each neighborhood for the joint lists.

* Equal differences of stationary actions $S_j=f(u_j)-yu_j$ agree through their third derivatives. Include the zero function among the differences.
* For **any** four inverse slopes $a,B,A,b$ from the joint lists, if $aB/(Ab)$ is rational, its derivative vanishes. Letters may repeat.

Indeed, for each smooth difference, a zero with a first nonzero derivative of order at most three is isolated by Taylor's formula. Apply the same fact to each ratio minus each rational constant. There are only countably many exclusions. We refer to the remaining levels as good. This convention concerns derivatives of the original smooth branches, with no assumption of analyticity or persistent ordering.

At a good level write $v_j=(a_j,\dot a_j)$. The contribution per unit $dy$ to $24\pi N_f$ is
$$
 \sum_j\frac1{a_j}\left(-\frac{q_j}{1+y}-\frac{3}{2(1+y)^2}\right)_+. \tag{1}
$$
In fact the Jacobian is $a_j$ in absolute value. On the set $g'=0$, one has $g''=0$ except possibly at isolated points of that set, so it contributes nothing. On the countably many intervals of $g'\ne0$ use ordinary substitution and sum nonnegative integrals. In particular removing the level zero and null sets of levels is legitimate without a uniform crossing bound.

## 3. What equality of data supplies

Write
$$
 D(s,k)=\int e^{isu}(e^{ik f(u)}-1)\,du .
$$
The intensity specifies $D(s,k)D(-s,-k)$ on $s>k>0$ by $s=\omega+\nu,\ k=\nu$. Both factors are entire by compact support. Equality extends from an open rectangle by one-variable identity twice. Hence the squared moduli agree for all real $s,k$.

At fixed good $y$, stationary phase gives
$$
 \sqrt{k/(2\pi)}D(-ky,k)
 =\sum_j \sqrt{a_j}\exp(ik S_j+i\pi\sigma_j/4)+O(k^{-1}),\qquad k\to+\infty .
$$
Insert a common smooth compact cutoff equal to one around the support, then the subtracted phase has no stationary point. The other phase has precisely the nondegenerate critical points listed above. Squaring and averaging against each exponential over $1<k<L$ as $L\to\infty$ gives equality of the grouped coefficients at each action difference. No remainder is differentiated. The first three negative derivatives of an action difference give the differences of $u,\sigma a,\sigma\dot a$, so we may group by those three coordinates as well.

Use real finite atomic measures, writing multiplication for convolution and a star for total reflection. Set
$$
 U=\sum_{\sigma=+1}\sqrt a\,\delta_{(a,\dot a,u)},\qquad
 V=\sum_{\sigma=-1}\sqrt a\,\delta_{(a,\dot a,-u)} .
$$
The real coefficients give $R=UU^*+VV^*$. The imaginary coefficients on strictly positive signed inverse-slope difference give $C=UV$ since the ordered pair must have signs $(+,-)$. Same-sign terms are real. This algebra has no zero divisors by taking the greatest atom in lexicographic order, and the same holds after projection. The unordered pair $UU^*,VV^*$ is determined since its sum is $R$ and its product $CC^*$. Indeed each candidate $P$ obeys $(P-UU^*)(P-VV^*)=0$. Exchange the two labels on the second list if necessary. The empty case follows from the diagonal mass.

We next compare one matched pair $W,\widetilde W$ with $WW^*=\widetilde W\widetilde W^*$. Each point has coordinates $(v,x)=(a,\dot a,x)$, weight $\sqrt a$ and a distinct time coordinate $x$ within its list. Let $M,N$ be their projections onto $v$. The coefficient of a projected point of height $a$ is an integer multiple of $\sqrt a$.
## 4. A moving order on the two coordinates

**Lemma.** At a good level either $M=N$ or all points of both projections have the same $q=\dot a/a$.

Use the pencil $L_\lambda(v)=\dot a-\lambda a$. In this proof an uppercase or lowercase height also denotes its point when used as the argument of a linear form or a measure. Write $v_A=(A,\dot A)$, etc. Exclude the finitely many $\lambda$ giving a tie between distinct points of the union. For every remaining parameter, the minimizing point $A$ and maximizing point $B$ are common to both lists. Indeed in the full autocorrelation order first by $L_\lambda$ and break ties by time. The outermost difference identifies $v_B-v_A$ and its coefficient is $\sqrt{AB}$, from a unique pair. This fixes $A,B$ by their difference and product. To recover the second coordinates as well, observe that at a good level equal heights have equal derivatives, by the rational-ratio convention applied to a ratio equal to one. Thus the two extremal points agree. In particular the two projected convex hulls coincide by continuity of support functions (also use the opposite order). This step also works when the two extreme heights coincide. A ratio of two equal heights is among our four-entry ratios by repeating the other two entries.

Let $q_-<q_+$ be the extremes of $q$ on the union, otherwise the lemma is proved. Work only in $q_-<\lambda<q_+$. Write $m=L_\lambda(A)<0$ and $H=L_\lambda(B)>0$. For a generic parameter define
$$
 c=N(A)/M(A)=M(B)/N(B)>0
$$
by projected autocorrelation at the extreme difference. Assume $N\ne M$. Then neither $N-cM$ nor $M-cN$ is zero, since a positive proportionality constant between $N$ and $M$ must be one. The identity
$$
 (N-cM)N^*=M(M-cN)^* \tag{2}
$$
uses only $NN^*=MM^*$. Let $a$ minimize $L_\lambda$ on the support of the first difference and let $b$ maximize it on the support of the second. Compare the unique least terms on both sides of (2). Their nonzero coefficients give
$$
 v_a-v_B=v_A-v_b,\qquad aB/(Ab)\in\mathbb Q. \tag{3}
$$
Indeed $c$ is rational by the integer multiplicities, so the ratio of the square roots is rational. In particular
$$
 q_a-q_A=q_b-q_B,\qquad a+b=A+B .
$$
Here the derivative convention applies to the ratio, even if the combinatorial matches only occur on a thin set of levels.

Put $l=a-A=B-b$ and $G=L_\lambda(a)-m=H-L_\lambda(b)>0$. Substituting the logarithmic derivative identity gives
$$
 \frac{m+G}{a}-\frac mA=\frac{H-G}{b}-\frac HB,
 \qquad
 G=\frac{l\,(a A H-b B |m|)}{(A+B)AB}. \tag{4}
$$
In particular $l\ne0$. All four chosen points and $c$ are constant within each open interval of generic parameters.

## 5. Why the ratio cannot jump

Consider adjacent intervals at a tie $\lambda_0$ strictly between $q_-,q_+$. Use subscripts 1 and 2 for the choices on the left and right. Let $m<0<H$ now denote the extreme values at the tie. Suppose $c_1\ne c_2$. Then both extrema must change. On the lower exposed face $A_1$ has the least height and $A_2$ the greatest, since the ordering subtracts $\lambda a$. On the upper face $B_1$ is the greatest and $B_2$ the least. In particular $A_1<A_2$ and $B_1>B_2$.

At $A_2$ the coefficient of $N-c_1M$ is nonzero. Thus its minimum as we approach from the left tends to $m$, and $a_1$ lies on the lower face. The same reasoning puts $a_2$ there, and $b_1,b_2$ on the upper face. Taking the two limits in (4) gives
$$
 \frac{a_1 A_1}{b_1 B_1}=\frac{|m|}{H}=\frac{a_2 A_2}{b_2 B_2}.
$$
The left fraction is at most $A_2 A_1/(B_2 B_1)$ and the right is at least that value. Equality forces
$$
 a_1=A_2,\quad b_1=B_2,\quad a_2=A_1,\quad b_2=B_1 .
$$
An interior point on the lower face would now have to cancel in both $N-c_1M$ and $N-c_2M$, by the definition of the first differing point from each side. This is impossible at a point of the union. The upper face has the same exclusion using $M-c_iN$. Hence each face has precisely its two endpoints. Equation (3) gives $v_{A_2}-v_{B_1}=v_{A_1}-v_{B_2}$.

Return to the unprojected autocorrelation. Write $X_i$ for the time measure at $A_i$ and $Y_i$ for that at $B_i$ in $W$, with the original weights; put tildes on the corresponding measures for $\widetilde W$. On the face of difference $m-H$ only the four indicated pairs are possible. Their two outer products $X_1Y_1^*,X_2Y_2^*$ agree separately with their tilded versions by the distinct extreme height differences. The two middle products
$$
 X_2Y_1^*,\quad X_1Y_2^*
$$
have the same sum and the same product as their tilded versions, the latter by multiplying the outer products. Thus they agree as an unordered pair. They cannot interchange because their greatest time atoms have coefficients $\sqrt{A_2B_1}>\sqrt{A_1B_2}$ in both lists. This uses the distinct times within each list, even for arbitrarily high projected multiplicity. Taking total masses in the equality for $X_2Y_1^*$ gives $c_2/c_1=1$, a contradiction. This proves constancy of $c$.

## 6. The sign contradiction

Now $a$ minimizes a fixed support and $b$ maximizes a fixed support. As $\lambda$ increases, $a,A$ are nondecreasing and $b,B$ nonincreasing. For instance adding the minimizing inequalities at two parameters gives $(\lambda_2-\lambda_1)(a_2-a_1)\ge0$.

Near $q_-$, $m$ tends to zero and $H$ stays positive, forcing $l>0$ by (4). Near $q_+$ it forces $l<0$. At a switch from positive to negative, the left and right values must satisfy
$$
 \frac{a_1 A_1}{b_1 B_1}\ \ge\ \frac{|m|}{H}\ \ge\
 \frac{a_2 A_2}{b_2 B_2}
$$
by one-sided limits, where $m,H$ are evaluated at the switch. Monotonicity gives the reverse ordering of the outer quantities, strictly if any of the four heights changed. A sign switch requires a change. This contradiction proves the lemma.
## 7. Radial lists and the last weight

Project $U,V$ to their first two coordinates. If either projection is recovered by the lemma, so is the other by cancelling it from the projected product $C$. This determines (1) by dividing each projected mass by the square root of its height to obtain the multiplicity.

It remains to handle the case in which each matched class lies on a ray $\dot a=q a$. If the two rays differ, each point of the projected $C$ has a unique decomposition along them. Projecting onto each summand therefore gives the corresponding measure times the total mass of the other, which is known as the positive square root of its autocorrelation mass. This again determines (1).

If both rays agree, only the combined weight $\sum_j1/a_j$ is needed. Here is a second identity, independent of the finite reconstruction. For fixed real $k$, Fourier inversion in $s$ gives equality of the autocorrelations of $e^{ik f}-1$ for the two motions. Subtracting the value at zero lag yields equality of
$$
 \int \big(e^{ik(f(u+t)-f(u))}-1\big)\,du
$$
at every lag $t$. This expansion uses translation invariance of the integrable subtracted terms. For $0<t<1$ recenter and rescale $k$ to obtain identical distributions of
$$
 m_t(u)=\frac{f(u+t/2)-f(u-t/2)}{t}
$$
on a common fixed bounded interval containing both enlarged supports (add back the same interval length to the characteristic functions). Since $m_t=g+t^2g''/24+O(t^4)$ uniformly, the coefficient of $t^2$ in the integral of any smooth $\phi(m_t)$ gives equality of
$$
 \int\phi'(g)g''\,du=-\int\phi''(g)(g')^2\,du.
$$
Taking $\phi''$ to be an arbitrary smooth compactly supported test and substituting on the monotone intervals yields equality almost everywhere of the densities
$$
 y\longmapsto\sum_{g(u)=y}|g'(u)|=\sum_j1/a_j .
$$
Critical points contribute zero to the measure. The identified common logarithmic derivative in the last case and this density give (1) at almost every remaining level. Integrating (1) completes the proof.

The short-lag step is needed here only for the energy observable. The argument leaves open the reconstruction of an arbitrary finite weighted list with no derivative information.
