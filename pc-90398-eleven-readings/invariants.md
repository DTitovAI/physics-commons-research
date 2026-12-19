# Supporting invariant estimate on the shell

This is an auxiliary derivation of the estimate of [Qian and Yu, §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/proof.md) in slightly different coordinates. It is included to make the sampling argument checkable without accepting an earlier submission on trust. No priority is claimed for this estimate. We use the [proposal note](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md) for the coordinate convention and moment comparison. See [the sampling theorem](proof.md) for the definitions of the profiles and the metric.

## 1. Use center moments before normalizing size

Write $p=(P_{11},P_{22},P_{33})$, $q=2(P_{23},P_{31},P_{12})$. As in §§3–5 of the source note, the group permutes the slots of both triples together and permits arbitrary sign changes of $q$ of product one. Indeed axis signs induce their pairwise products, and negating the whole transformation fixes the action while reversing the determinant.

Let $\epsilon$ be the largest discrepancy between the center moments of orders 1 through 4 on [111] and 1 through 9 on [136], **multiplying each center** by 3 and 46 respectively before taking powers. This definition uses the unlabelled laws with all multiplicities. For the original tensors,
$$
 \epsilon\le C_1 E(P,Q).
$$
For completeness multiply a difference of two unscaled Lorentzian profiles by the product of all their quadratic denominators. Each center lies in $[-1,1]$. This monic denominator has bounded coefficients and bounded norm on the window. The numerator has bounded degree and sup norm $O(E)$ there, hence every coefficient is $O(E)$ by fixed polynomial interpolation. Division at infinity controls any fixed number of Laurent coefficients by $O(E)$. The coefficient at order $z^{-2-j}$ of a single line at $b$ is
$$
 \frac{(b+i)^{j+1}-(b-i)^{j+1}}{2i}=(j+1)b^j+\text{terms of lower degree}.
$$
Triangular inversion and the two fixed rescalings prove the claim, including when lines merge.

## 2. Invariants on the unit shell

Put
$$
 U=\sum_i q_i^2/3,\quad W=q_1q_2q_3,\quad y_i=q_i^2-U,
$$
$$
 A=\sum p_i^2,\quad B=\sum y_i^2,\quad V=\sum p_i y_i,\quad
 (R,L,H,T)=\sum_i(p_i^3,p_i^2y_i,p_i y_i^2,y_i^3).
$$
Both $p,y$ have sum zero. Use these definitions separately on each tensor. Denote the largest absolute difference of these nine invariants by $D$. All are bounded on the ball. In particular $T=3W^2-3U^3+3UB/2$. I claim
$$
 D\le C_2\epsilon\quad\text{whenever}\quad
 \max(\|P\|_F,\|Q\|_F)=1. \tag{1}
$$

Use $\Delta$ for differences and $M_j$ for the [136] moments in our scaling. The first scan averages $\sum\sigma_i q_i$ over the four sign triples of product one. Its moments 2,3,4 are $3U,6W,21U^2-2B$. Thus $\Delta U,\Delta W,\Delta B,\Delta T=O(\epsilon)$. From the [136] moments $M_2$ and $M_4$ one gets $\Delta A,\Delta L=O(\epsilon)$, since
$$
 M_2=1009 A/3+369U,\qquad
 M_4=1018081 A^2/6+744642 AU+20547B-97974L+195777U^2 .
$$
The next two relevant identities are
$$
 M_3=25327 R/3-7029 V+1944W,
$$
$$
 M_5=(127774715 A/18+31152210 U)R
 -(11820435 A+10825110 U)V-508815H+(6538320 A+2391120 U)W .
$$
In particular $D\le C(\epsilon+|\Delta V|)$. If (1) fails there is a sequence with $\Delta V\ne0$ and $\epsilon/|\Delta V|\to0$, allowing even exact collisions. Take convergent subsequences of both tensors. In the limit $A,B,U,W,L,T$ are common to both with $A+3U/2=1$ and
$$
 \Delta R/\Delta V\to\alpha=21087/25327,\qquad
 \Delta H/\Delta V\to\beta=(-788029A+2014920U)/67842.
$$
The second formula follows by taking the difference of $M_5$ and inserting the first. Variations of all fixed coordinates divided by $\Delta V$ vanish.

For the three potentially different coordinates let $V,R,H$ now denote their limiting **midpoints** and put $J=\lim(\Delta V/2)^2$. A polynomial $f$ in the invariants has limiting divided difference
$$
 [f]_1=\frac{f(V+Z,R+\alpha Z,H+\beta Z)-f(V-Z,R-\alpha Z,H-\beta Z)}{2Z}
 \bigg|_{Z^2=J}, \tag{2}
$$
where the division is polynomial and the other coordinates are held fixed. Likewise $[f]_0$ is the half-sum, evaluated at $Z^2=J$. This follows by writing the actual two endpoints as midpoint plus or minus $\Delta V/2$ times the vector of actual difference ratios and passing to the limit in polynomials. In particular (2) remains valid at $J=0$, without estimating the rate of approach to a singular orbit.

All relations identically zero on tensors have both parts zero. Also $[M_j]_1=0$ for $j\le9$. The [algebraic certificate](secants.md) proves that these equations force $A=U=0$, impossible on the shell. This proves (1).
