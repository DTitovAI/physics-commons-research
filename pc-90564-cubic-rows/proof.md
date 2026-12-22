# The two-ququint bound for conditional cubic phases

For the product Pauli convention of [PC-90564](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90564), write $\omega=e^{2\pi i/5}$, use indices in $\mathbb F_5$, and let $E$ denote a uniform average over one index. Consider
$$c_{xz}=\frac{\sqrt{p_x}}5 e^{i\theta_x}\omega^{Cz^3+A_xz^2+B_xz},\qquad E p=1,\quad p_x\ge0.$$
The phases $\theta_x$ are arbitrary real numbers. The five coefficients of each of $A,B$ are arbitrary field elements, as is the common coefficient $C$. Write $v=E(p-1)^2$. Then

* for $C\ne0$, $625P\ge49+v(4-8\sqrt v+49v/4)$,
* for $C=0$, $625P\ge49+2v+7v^2+4v^3$.

In particular equality with 49 requires uniform weights. This family contains the trace cubic in any linear coordinate system. It also covers the Clifford orbit of the family by Pauli permutation. For example it covers arbitrary coherent superpositions of five first-coordinate labels conditioned on *any* one-ququint stabilizer vectors. Indeed those vectors are eigenvectors of at most five of six Pauli lines. Choose an unused line as the second-coordinate computational axis by a Clifford rotation. Every other line has an eigenvector recurrence under a nonzero translation with an affine phase difference, giving just a quadratic phase. The weights and relative phases are unrestricted.

## Proof

For shift $(s,t)$ write $W(u,b)$ for its overlap in the question with frequency $(u,b)$. Put $w_x=p_xp_{x+s}$, $m_s=E w$. Removing the factor $\sqrt{p_x}/5$ leaves a unit phase $f_x(z)$ also defined at zero rows. Put $Z_x(b)=E_z f_x(z)\overline{f_{x+s}(z+t)}\omega^{bz}$. Then
$$W(u,b)=E_x\sqrt{w_x} Z_x(b)\omega^{ux},\qquad H_b=\sum_u|W(u,b)|^2=E_x w_x|Z_x(b)|^2.$$
Thus $\sum_b H_b=m_s$. For each shift Cauchy gives
$$25\sum_{u,b}|W(u,b)|^4\ \ge\ 5\sum_b H_b^2=m_s^2+5\sum_b(H_b-m_s/5)^2.$$
The quadratic coefficient in the row difference is $A_x-A_{x+s}-3Ct$. If nonzero, the five powers $|Z|^2$ are all $1/5$ by differencing the quadratic sum. Otherwise all mass is at one frequency. Let $L_b$ be the sum of $w_x$ of these exceptional rows at $b$, and $L=\sum_b L_b$. The last variance term is exactly
$$\tfrac15\sum_b L_b^2-\tfrac1{25}L^2.$$
In particular collisions can only improve the first term relative to the sum of individual squares.

Let $\hat p(u)=E_x p_x\omega^{ux}$, $T=\sum_{u\ne0}|\hat p(u)|^4\ge v^2/4$. Then $\sum_s m_s^2=5(1+T)$, $m_0=1+v$. The zero shift contributes exactly $25(1+T)$ to $625P$. For $C\ne0$ and fixed $s\ne0$, each row is exceptional at precisely one $t$. Summing the variance over these five $t$ gives at least $E w^2-m_s^2$ since $\sum_t L(t)^2\le(\sum_t L(t))^2$. Use just the baseline for the four shifts with $s=0,t\ne0$. Since $\sum_s E w^2=5m_0^2$ this gives
$$625P\ge45+45T+5m_0^2-Ep^4.$$
With $d=p-1$ one has $\max |d|\le 2\sqrt v$ by the zero sum and Cauchy on the other four coordinates. Hence $E d^3\le2v^{3/2}$ and $E d^4\le4v^2$. Expanding proves the first bound, whose quadratic in $\sqrt v$ is strictly positive.

If $C=0$, at all four shifts $(0,t\ne0)$ every row is exceptional. Each contributes at least $E p^4$ including the baseline. Thus
$$625P\ge50+50T+4Ep^4-5m_0^2.$$
Hölder gives $Ep^4\ge (Ep^2)^3$ since $Ep=1$. Discarding $50T$ proves the second assertion.

For the two equality examples take $p_x=1$ and phase exponent $\operatorname{Tr}_{25/5}((1+k\sqrt2)(x+z\sqrt2)^3)$ in $\mathbb F_{25}$, where $k=1$ gives $C=8$ modulo five and $k=0$ gives $C=0$. For a nonzero shift $a$ the quadratic difference has polar form given up to sign by $\operatorname{Tr}_{25/5}(6a(1+k\sqrt2)uv)$. This is nondegenerate by the trace pairing. Thus each of the 24 nonzero shifts gives 25 overlaps of modulus $1/5$. At the zero shift only the identity survives. Both examples have $625P=49$. For independent cubic coefficients see [the extension](independent.md).
