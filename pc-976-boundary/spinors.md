# A strict mass gap for the determinant-normalized class

A comparison for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976), with the one-component conventions of [the original construction](https://github.com/DTitovAI/physics-commons-research/blob/17b3f710bcb89c0347e5388fb3f94de7217231dd/pc-976/proof.md), equations (1), (2), (7). The conclusion here is about the earlier one-component rule. The two-component observable in [the main text](proof.md) has a different normalization. All quantities below are dimensionless at radius one.

## 1. What is being compared

Take a unit three-ball with the following smooth deformation of the data. In the collar write $Y=(3x_3^2-1)/2$ on the round unit sphere and choose smooth radial cutoffs $F,G$ zero off the collar, $F(1)=0$, $F'(1)=G(1)=1$. Put
$$
 g=dr^2+r^2 e^{\epsilon F Y/2}\omega,\qquad
 K=-g/2+\epsilon GY(g-dr^2)/4.
$$
On the boundary $A=1+\epsilon Y,\ B=3,\ Z=0$, both shears vanish. The dominant constraint is strict on the compact ball at zero parameter (scalar constraint $3/2$, zero current), hence still holds for sufficiently small $|\epsilon|$. A constant boost sets $B=2$ and $A/2=AB/4=C+\eta Y$ in that gauge, where $C=3/4$, $\eta=3\epsilon/4$. Let $D=D^+$ be the round chiral Dirac operator. Write
$$
 Q_\eta=(D^*D-C-\eta Y)/2,\qquad L=(1-C)/2=1/8.
$$
We write $D^*$ for the opposite chiral operator. The column scalar product is the integral with $d\omega/(2\pi)$. The original mass is $m_s=\sqrt{\lambda_1\lambda_2}$ from the bottom two eigenvalues of $Q_\eta$. For $|\eta|<1/4$ the form is strictly positive.

Trivialize the rank-two spin bundle as on the Euclidean unit sphere, with $\Pi_\pm=(I\pm\sigma_x)/2$. Write a pair of plus sections as a matrix $u$ with two columns. Fix the first component equation in this orientation, namely the full columns are $M(u)=u+Du$ in the gauge $B=2$. Impose only that $W(u)=\det M(u)$ is constant, nonzero. Use
$$
 m(u)=\sqrt{\det H(u)}/|W(u)|,\qquad
 H_{ij}(u)=\langle u_i,Q_\eta u_j\rangle_{\rm col}.
$$
At $B=2$, $Z=0$, the recovered minus row $2Tu/B$ of the earlier prescription is $Du$. The energy form divided by $4\pi$ is then exactly $H$ above, since $A/2=C+\eta Y$. The determinant of the full two-column matrix is computed in a unit spin frame, so it is independent of an $SU(2)$ change of trivialization.

The comparison allows *any* rule for the other equation and any smooth pair satisfying these conditions. Changes in chirality, normalization or the boundary form are outside the theorem. For motivation see [Reall (29)–(32), (38)–(41)](https://arxiv.org/pdf/2410.11956#page=13) and the [literature comparison](background.md). This is a theorem about an explicit mathematical class. It cannot identify every prescription in [Bergqvist 1992](https://doi.org/10.1088/0264-9381/9/8/012) without the full text.

**Theorem.** As $\eta\to0$,
$$
 m_s=L-\eta^2/48+O(|\eta|^3),\qquad
 \inf_{W=\mathrm{const}\ne 0}m(u)=L-\eta^2/65+O(|\eta|^3).
$$
Consequently **every** such pair has strictly larger mass at sufficiently small nonzero deformation. The leading gap is $17\eta^2/3120$ for the infimum. No regular dependence of the compared rule on $\eta$ is assumed.

## 2. A bound uniform over all pairs

Right multiplication by a constant invertible complex matrix changes $H$ by congruence and $W$ by its determinant. First make $W=1$, then use a determinant-one change of basis to set $H=mI$ (multiply by $\sqrt{m}\,H^{-1/2}$). Conversely, at $W=1$, $\operatorname{tr}H/2\ge m$. The desired infimum therefore equals the infimum of
$$
 E_\eta(u)=(u,Q_\eta u),\qquad
 (u,v)=\operatorname{Re}\ \mathop{\rm av}\operatorname{tr}(u^\dagger v),\qquad
 \mathop{\rm av}=\int d\omega/(4\pi)
$$
at $W=1$. The factor of two converts column normalization to half the matrix trace.

Set $J M=\operatorname{adj}(M)^\dagger$, a real-linear orthogonal self-adjoint involution on matrices. It satisfies $J(MN)=(JM)(JN)$, $J\Pi_\pm=\Pi_\mp$ and $\operatorname{Re}\det M=\frac12\operatorname{Re}\operatorname{tr}(M^\dagger JM)$. For real $z$ define the symmetric form
$$
 B_z(u,u)=\mathop{\rm av} z\operatorname{Re} W(u),\qquad
 B_z u=\tfrac12[z J(Du)+D^*(zJu)] .
$$
The second identity follows by polarization, since $J$ swaps the two lines. In particular $|B_z(u,u)|\le\|z\|_\infty\|u\|\|Du\|$ for the averaged matrix norm.

Put $U=\Pi_+$, $V=\Pi_-$, so $DU=V,\ D^*V=U$. The nullspace of $F_0=Q_0-L B_1$ is exactly $\mathcal K=\{UA:\ JA=A\}$, where $A$ is a constant matrix. Indeed the bottom space of $D^*D$ is $UA$ with arbitrary $A$ and $B_1(UA)=UJA$. On its real orthogonal complement to $\mathcal K$ within that space $F_0=2L$. On higher modes $\|Du\|\ge 2\|u\|$ by the unit-sphere spectrum $k^2$, $k=1,2,\ldots$. Hence
$$
 (u,F_0u)\ge \tfrac12(\|Du\|^2-C\|u\|^2)-L\|u\|\|Du\|
$$
there. These invariant blocks give $(z,F_0z)\ge\|z\|_1^2/8$ for $z\perp\mathcal K$, with $\|z\|_1^2=\|z\|^2+\|Dz\|^2$. Here and below the orthogonal complement is real. A unit vector of $\mathcal K$ is $UA$ with $A\in SU(2)$, by the explicit two-by-two identity $JA=A$. Right $SU(2)$ preserves all the forms.
## 3. The constraint and its multiplier

Let $T=c(dY)$, $P=YU$, $S=TV$. Clifford multiplication by a real tangent vector is traceless anti-Hermitian, so $JT=T$. Direct round identities give
$$
 DP=YV+TU,\quad DS=6YV,\quad D^*(YV)=P+S,\quad D^*(TU)=6P.
$$
Indeed the product rules use $\nabla_a^S U=-c_a V/2$, $\nabla_a^S V=-c_a U/2$, the Clifford contraction of the Hessian is $-\Delta Y=6Y$, and $\sum c_a T c_a=0$ in two dimensions. For example $B_1P=\frac12[J(YV+TU)+D^*(YV)]=P+S$ and $B_1S=\frac12[J(6YV)+D^*(TU)]=6P$. Both $P,S$ are orthogonal to the whole bottom space. For $P$ this follows from the averages of $Y,xY$, for $S$ from $S=D^*(YV)-P$. In the real matrix norm the vectors are orthogonal with squared norms $1/5,6/5$. The resulting actions are
$$
 B_1 P=P+S,\quad B_1 S=6P,\quad B_Y U=P+S/2,
$$
$$
 F_0P=3P+(C/2)S,\qquad F_0 S=3C P+(6-C)S/2.
$$

Take $h=-2/13,\ b=1/65$ and subtract the real determinant with a varying multiplier:
$$
 F_\eta=Q_\eta-B_{L-b\eta^2+h\eta Y}=F_0+\eta F_1+b\eta^2B_1,\qquad F_1=-Y/2-h B_Y.
$$
The vector $p=2(P-S/3)/13$ satisfies
$$
 F_0p=-F_1 U=(1/2+h)P+(h/2)S,\qquad
 (p,F_0p)=b,\qquad (U,F_1U)=0.
$$
Also $W'(U)p=\operatorname{tr}(p+Dp)=0$ pointwise, since the traces for $P,S$ are $2Y,6Y$ respectively. The multiplier thus enforces the correct first variation without assuming that minimizers exist.

For any pair apply a right $SU(2)$ rotation so its $\mathcal K$ projection is $tU$ with $t\ge0$. Write $u=t(U+\eta p)+z$, $z\perp\mathcal K$. The constant, linear and quadratic terms of $(U+\eta p,F_\eta(U+\eta p))$ vanish. The residual $F_\eta(U+\eta p)$ is $O(\eta^2)$ in the dual of the form norm. For small $|\eta|$ the complement still has lower bound $\|z\|_1^2/16$, by the bound on $B_z$ above. Completion of the square in $\|z\|_1$ yields
$$
 (u,F_\eta u)\ge -K_1 t^2|\eta|^3
$$
with a uniform constant. For $W=1$ we need only consider $E_\eta\le L$ since $U$ gives $L$. Then $t^2\le\|u\|^2\le L/(L-|\eta|/2)$. As $\mathop{\rm av}Y=0$, this proves the required lower bound $L-b\eta^2-O(|\eta|^3)$.

This lower bound applies even if the rule for selecting spinors is nonlocal or discontinuous at the reference sphere. For sharpness put $u_0=U+\eta p$. Its reconstructed determinant is $1+O(\eta^2)$ in every fixed smooth norm. For any smooth scalar $s$, $W(su)=s^2 W(u)$, since the extra row $c(ds)u$ is a multiple of the plus row in a graded frame. Thus $u=W(u_0)^{-1/2}u_0$ is admissible, using the square root near one. This changes $u_0$ by $O(\eta^2)$ in form norm. The residual estimate implies a change of only $O(\eta^4)$ in $(u,F_\eta u)$. Its energy attains the asserted expansion.

## 4. Unconstrained spectral pair

The reduced inverse on the higher modes gives
$$
 q=(D^*D-1)^{-1}P=(5P-S)/24
$$
by the same identities. For each constant column $\chi$, $q\chi$ lies in the higher modes. In column normalization
$$
 \langle U\chi,YU\chi\rangle=0,\qquad
 \langle P\chi,q\chi\rangle=|\chi|^2/24 .
$$
Indeed $\|P\chi\|^2=|\chi|^2/5$ by parity, and the integral of $P^\dagger S$ is zero. In the Pauli representation it is the integral of $Y(T-\sigma(\nabla Y))/2$. The cross product $x\times\nabla(Y^2)$ integrates to zero by rotation invariance and $\nabla(Y^2)$ integrates to zero by parity.

For the two-dimensional trial space $(U+\eta q)\chi$, the Rayleigh quotient is $L-\eta^2/48+O(|\eta|^3)$ uniformly on unit columns. For the reverse bound write any unit section as $(U+\eta q)\chi+v$ with $v$ orthogonal to all $U$ columns. Then $|\chi|\le1$ and $(Q_\eta-L)(U+\eta q)\chi=-\eta^2Yq\chi/2$. The complement has gap at least $(3-|\eta|)/2$, so absorbing the cross term costs $O(\eta^4)|\chi|^2$. The lower bound follows for every unit section. Min–max gives the common expansion for both lowest levels, hence for their geometric mean. This finishes the comparison.

[Independent polynomial checks](verify.py) use one angular coordinate. The uniform lower bound over arbitrary smooth, possibly nonsymmetric pairs comes from the coercive estimate above.
