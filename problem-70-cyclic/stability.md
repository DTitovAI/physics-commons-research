# Uniformity at a degenerate edge

**Proposition.** Let $P$ be any cyclic rank-four orthogonal projector on two qutrits in the notation of [Theorem 1](proof.md). Put $t=(1+\sqrt{17})/4$, $R=I+tP$, $\varepsilon=1/4000000$. If $Y=Y^*$ satisfies $Y^\Gamma\succeq0$ and $\|Y-R\|_F\le\varepsilon$, then $Y$ is separable. In trace-one units the radius is $\varepsilon/(9+4t)$. No block pattern is imposed on the perturbation. For a rank-four projector $Q$ within Frobenius distance $\varepsilon/t$ of $P$, the hypothesis on $I+tQ$ is automatic by the APPT threshold below.

## Threshold

For unit Schmidt amplitudes proportional to $(1,s,r)$ with $1\ge s\ge r\ge0$, put $A=1+s^2+r^2$. The partial transpose of the unnormalized pure projector has the squares $1,s^2,r^2$ and pairs $\pm s,\pm r,\pm sr$. This follows directly by taking the symmetric and antisymmetric combinations of the two ordered basis vectors at each pair. Its four smallest values sum to $-s-r-sr+r^2$. Writing $q=t/(1+t)$,
$$
 A-t(s+r+sr-r^2)=\frac{2+t}{4}(1-s)^2+(1+t)(r-q(1+s)/2)^2\ge0 .
$$
This proves APPT by minimization over all four-planes, and the indicated minimizing spectrum is attained at $s=1,\ r=q$. The threshold was known, in particular from [Arunachalam, Johnston and Russo](https://arxiv.org/abs/1405.5853). The [additional calculations](projectors.md) include the extremal cyclic examples and an alternative rank-four allocation. We claim no priority for these noise values.

## Uniform radius

Put $\lambda=\lambda_{\min}(Y^\Gamma)\ge0$. The [spectral stability result](face/spectral.md) applies when $\lambda+\varepsilon\le17/5000$ since the distance between the ordered spectra is at most $\varepsilon$ by the Hermitian eigenvalue perturbation bound. Hence assume $\lambda>17/5000-\varepsilon$.

Let $\mu=\lambda_{\min}(M(R^\Gamma))$. We know $\mu\ge0$ from the simultaneous choice of the three edge phases for any single triangle. If $\mu\ge\varepsilon$, then the perturbation statement of Theorem 1 applies because $1-3t/4>\varepsilon$. Suppose $\mu<\varepsilon$. Take an attaining triangle and the global diagonal unitary $L$ making its three transposed edges nonpositive. Its minimizing vector may be taken nonnegative by replacing each component by its absolute value. The three cells have distinct rows and columns. After local permutations, this vector has the form $z=(|00\rangle+s|11\rangle+r|22\rangle)/\sqrt A$ above. Use the permuted coordinates for $P,L,Y$ and put $P'=LPL^*$. Thus $\langle z,(I+tP')^\Gamma z\rangle=\mu$.

Let $P_0$ project onto the antisymmetric space plus $|22\rangle$. It is a minimizing four-plane for $A(zz^*)^\Gamma$. The gap from the fourth to the fifth eigenvalue is $sr-r^2$. The mass of $P'$ outside that plane equals $\|P'-P_0\|_F^2/2$. The excess in energy is at least this mass times the gap, so
$$
 3\varepsilon>\mu A\ge
 \tfrac{2+t}{4}(1-s)^2+(1+t)(r-q(1+s)/2)^2+
 \tfrac t2 r(s-r)\|P'-P_0\|_F^2.
$$
It follows that $s>0.999$, $0.559<r<0.563$, and $r(s-r)>6/25$. Thus
$$
 t^2\|P'-P_0\|_F^2<6t\varepsilon/(6/25)<(3/1000-\varepsilon)^2.
$$
The diagonal transformation $L$ can be nonlocal. We use it only to estimate distance. Since $P_0$ and $L$ both commute with each simultaneous sign $D\otimes D$, the reference matrix $I+tL^*P_0 L$ belongs to the sign-invariant subspace.

Let $Z$ be the orthogonal projection of $Y$ onto that subspace, obtained by averaging these local signs. The bound just proved gives $\|Y-Z\|_F< b=3/1000$. The averaging preserves $Z^\Gamma\succeq\lambda I\succ bI$. Also $Z-bI$ has eigenvalues between $1-\varepsilon-b$ and $1+t+\varepsilon-b$. Their ratio is below $7/3<1+\sqrt2$. Apply the [sign-invariant theorem](sign/sign.md) to $Z-bI$ and the [separable ball](https://arxiv.org/abs/quant-ph/0204159) to $bI+Y-Z$. The sum is $Y$. The [rational check](uniform.py) verifies the rounding steps. This is a sufficient radius, with no optimality claim.
