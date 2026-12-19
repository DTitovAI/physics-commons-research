# A deterministic calculation for the finite Hermite step

We derive the part of [P. Lian's entropy-dissipation formula](https://hexagonmath.org/abs/2612.01035) needed for [inequality (2)](proof.md), using the heat equation in the single complex translation parameter. The Bargmann kernel, current variance and tight-frame cancellation are from that work. The calculation below works with polynomial inputs only.

Take a normalized finite Hermite sum, represented by a polynomial $F$ of degree $m$. Use $g=g_{t,z}$, $q=\|g\|^2$, $u=g/\sqrt q$, $v=v_t$ as in the main proof. The inner product is linear in the second slot. The identities
$$
 \partial_t g=-Ng/2,\quad \partial_z g=a_t^{-1}ag,\quad
 v'=a_t^2,\quad \partial_v\mu_v=\partial_z\partial_{\bar z}\mu_v
$$
follow by differentiation, with $\partial_z=(\partial_x-i\partial_y)/2$ for $z=x+iy$. The last identity is for the Gaussian density. Consequently the derivative of a Gaussian average is the average of
$$
 \mathcal L=\partial_t+a_t^2\partial_z\partial_{\bar z}
$$
on the integrand, by integration by parts. We use compact subintervals of $t>0$ first. Squared norms satisfy
$$
 \mathcal L q=-\langle g,Ng\rangle+\|ag\|^2=0,\qquad
 a_t^2|\partial_z q|^2=|\langle g,ag\rangle|^2 .
$$
Also $\int q\,d\mu_v=1$ because $a_tw+z$ has standard complex Gaussian law for independent $w\sim\mu$, $z\sim\mu_v$.

For one angle let $G=U_\theta g$ in position coordinates and $p=|G|^2$. The lowering operator rotates by a phase under $U_\theta$. In the spatial variable $\xi$, using $a=(\xi+\partial_\xi)/\sqrt2$ and $N=(\xi^2-\partial_\xi^2-1)/2$, one obtains
$$
 \mathcal L p=|aG|^2-\Re(\bar G NG)
 =\tfrac14 p''+\tfrac12(\xi p)',\qquad
 a_t^2|\partial_z p|^2=p|aG|^2 .
$$
The weighted entropy is $q h_u(X_\theta)=-\int p\log p\,d\xi+q\log q$. Define $I(p)=\int_{p>0}(p')^2/p$. The Gaussian average of the weighted entropy has derivative equal to the Gaussian average of
$$
 \frac14 I(p)-\frac q2-\|aG\|^2+
 \frac{|\langle g,ag\rangle|^2}{q}. \tag{3}
$$

Here is a justification at zeros. In place of $p\log p$ use $(p+\eta)\log(p+\eta)-\eta\log\eta$ with $0<\eta\le1$. The spatial integrations by parts and the Gaussian chain rule give, for the negative of its spatial integral,
$$
 \frac14\int\frac{(p')^2}{p+\eta}
 -\frac12\int[p-\eta\log(1+p/\eta)]
 -\int \frac{p}{p+\eta}|aG|^2 .
$$
For fixed $\eta$ all differentiations are justified on compact time intervals by polynomial bounds in $z$ times the Gaussian decay in $\xi$, with Gaussian integration in $z$. For the $q\log q$ term the top polynomial coefficient of $g$ is nonzero uniformly over such time intervals, giving a positive lower bound on $q$. In passing $\eta$ to zero the three spatial integrands are dominated, up to constants, by $|G'|^2,p,|aG|^2$. Each $G$ is a nonzero polynomial times a Gaussian and its zero set is null. The regularized entropy functions in absolute value are bounded by $C(\sqrt p+p^2)$ uniformly in $\eta$, by integrating $1+\log(s+\eta)$ from 0 to $p$. Thus the integrated derivative formula on every compact time interval gives (3).

For $w=U_\theta u$ write $J=\Im(\bar w w')$ and
$$
 V(w)=\int_{|w|>0}\frac{J^2}{|w|^2}-\left(\int J\right)^2 .
$$
The real and imaginary parts of $\bar w w'$ give $\operatorname{Var}_wP=I(|w|^2)/4+V(w)$. Furthermore $\|au\|^2-|\langle u,au\rangle|^2=(\operatorname{Var}_wQ+\operatorname{Var}_wP-1)/2$. Hence (3) is
$$
 q\left[\frac{\operatorname{Var}_wP-\operatorname{Var}_wQ}{2}-V(w)\right].
$$
The symmetrized cross covariance equals $\int(\xi-\langle Q\rangle_w)J(\xi)d\xi$. Cauchy–Schwarz for the position density and the centered velocity $J/|w|^2-\int J$ gives $V(w)\ge\operatorname{Cov}_w(Q,P)^2/\operatorname{Var}_wQ$.

Sum over the three directions. The variance differences cancel pointwise by the outer-product identity. Integrate between positive times and take the endpoints to zero and infinity. To see the endpoint values put $z=\sqrt v\,z'$ with $z'$ standard complex Gaussian. At zero the conditional vector approaches the input. At infinity it approaches the constant polynomial $F(z')$ before normalization. Its zeros form a null set. On the unit sphere of the fixed finite Hermite span the entropy is bounded and continuous by the Gaussian envelope, and $q$ is bounded by a fixed polynomial in $|z'|$ for all these times. Dominated convergence therefore gives the initial entropy and the vacuum entropy at the two endpoints. The nonnegative integral of $qV$ passes by monotone convergence. The covariance estimate proves (2).
