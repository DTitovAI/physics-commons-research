# A translated energy bound for the Josephson cell

Denis Titov · [PC-90401](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90401)

## Additional claims and dependencies

The main contribution relative to [issue 3667](https://github.com/OpenRSI-Foundation/physics-commons/issues/3667) is the **uniform stability and rigidity of nearly optimal physical designs**. See [the cell stability estimate](stability.md) and [the physical theorem (10) and limiting local measure](physical.md). The qualitative limit and uniqueness below also appear in issue 3667. The proof of that common result is included to establish the quantitative inputs, especially strict contact of the auxiliary function. See [the comparison](review.md).

For every $c,s>0$ and every integer $M\ge1$ the finite-cell minimum in [Zhang and Cui, Section 2](https://github.com/DelicateNorman/josephson-reverse-current/blob/bcbf494bc93a08ed3b2741440b914d961d1921bd/proof.md) is exactly $R(c,s)$. The minimizing probability is the uniform comb up to rotation. With their finite-cell reduction (Sections 3–9) this proves
$$\lim_{N\to\infty}N b_N(c,s)=1+R(c,s).$$
This uses their existing written reduction, including the cost of the forward peak. We include a derivation of the cell bound. We give the auxiliary interpolation theorem in [interpolation.md](interpolation.md), with the two ranges proved in [narrow.md](narrow.md) and [broad.md](broad.md).

Write $\lambda_j=(4s^2+\pi^2 c^2(2j+1)^2)^{1/2}$. With $W(t)=2\pi ct\sum_{j\ge0}e^{-\lambda_jt}$, define
$$V_M(x)=\frac{2M}{\pi}\sum_{n\ge1}\frac{W(n/M)}{n}\sum_i w_i\sin(n(x-\theta_i)).$$
The cell value is $\max V_M$, and $r_M$ is its minimum over probabilities with at most $M$ atoms. The function for one atom at zero with $M=1$ has maximum $R$. On the uniform comb only multiples of $M$ survive, giving this same maximum.

### 1. Translate the sites before averaging

Take any maximizing phase $a$ for the one-atom function. We have $0<a<\pi/2$. Indeed after division by $4c$ the function is a sum of
$$\frac{q\sin a}{1-2q\cos a+q^2},\qquad q=e^{-\lambda_j}.$$
It is positive on $(0,\pi)$ and nonpositive on the other half. Every summand has negative derivative on $[\pi/2,\pi]$. The series and its derivatives converge uniformly.

Let $m=2s$, $F(v)=\tanh(v/(2c))$ and
$$p(u)=\tfrac12\frac{d}{du}\left(\frac{u}{\sqrt{u^2+m^2}} F(\sqrt{u^2+m^2})\right).$$
Its characteristic function is $W(|t|)$ with value one at zero, as proved in Sections 3–4 of the proposal. In units of one grid spacing set
$$K(x)=\int_{-a}^a p(2\pi x+u)\,du,\qquad x_i=M\theta_i/(2\pi).$$
Averaging at the translated atoms and cancelling the antisymmetric terms gives
$$
 \max V_M\ \ge\ \sum_i w_i V_M(\theta_i+a/M)
 = M\sum_{i,j}w_iw_j\sum_{\ell\in\mathbb Z}K(x_i-x_j+\ell M)-a/\pi. \tag{1}
$$
With Fourier convention $e^{-2\pi itx}$, $\widehat K(0)=a/\pi$ and $\widehat K(t)=W(|t|)\sin(at)/(\pi t)$. This gives (1) by periodization. The series converge absolutely by the $O(|x|^{-3})$ tail and exponential frequency decay. On the unit grid (1) is an equality with right hand side $\sum_{k\in\mathbb Z}K(k)-a/\pi=R$. This use of one common shift avoids any optimization of separate harmonics.

### 2. Positive Gaussian mixture

Put $D(z)=F'(\sqrt z)$. It is a positive mixture of $e^{-qz}$ for $q>0$. Indeed the product for $\cosh$ gives
$$ D(z)=\frac1{2c}\prod_{j\ge0}\left(1+\frac{z}{\pi^2c^2(2j+1)^2}\right)^{-2}.$$
Each factor is the Laplace transform of a gamma variable of shape two with the displayed denominator as rate. The independent sum is finite a.s. by summability of expectations. With $z=u^2+m^2$,
$$2p(u)=D(z)+m^2\int_0^1 \frac{D(t^2z)-D(z)}{z}\,dt.$$
For each exponential the divided difference inside the integral is $\int_{t^2 q}^q e^{-vz}\,dv$. Thus $p$ is a positive mixture of centered Gaussians in $u$, with no atom at zero precision. Tonelli applies. Consequently $K$ is a positive mixture, up to positive factors, of
$$K_{p_0,b}(x)=\frac1{2b}\int_{-b}^b e^{-p_0(x-u)^2}\,du,\qquad p_0>0,\quad b=a/(2\pi)<1/4.$$
The interval average matters. Ordinary optimality for completely monotone functions of squared distance alone would not justify this step.

### 3. The weighted periodic inequality

Fix one such averaged Gaussian $K_*$, and take the auxiliary $h$ proved in the companion files. It satisfies $h\le K_*$, has equality at every nonzero integer, has $\Delta=K_*(0)-h(0)>0$, and has continuous nonnegative Fourier transform supported on $[-1,1]$, strictly positive in its interior. Both functions decay at least quadratically. Merge coincident sites. Retain just the diagonal with $\ell=0$ in the nonnegative error, and periodize $h$ by its Fourier series. Then
$$
 M\sum_{i,j}w_iw_j\sum_\ell K_*(x_i-x_j+\ell M)
 \ \ge\ M\Delta\sum_i w_i^2+
 \sum_{k\in\mathbb Z}\widehat h(k/M)\left|\sum_i w_i e^{2\pi ikx_i/M}\right|^2
 \ \ge\ \Delta+\widehat h(0)
 =\sum_{k\in\mathbb Z}K_*(k). \tag{2}
$$
The second step uses $\sum_iw_i^2\ge1/M$ and the last step uses period one, since $\widehat h(\pm1)=0$. Equality forces $M$ equal weights and vanishing first $M-1$ power sums of the phases. Newton's identities give the rotated comb. Integrating (2) for the two nonnegative energies gives the result for $K$ with the same strictness. Combining with (1) proves the theorem.

### Scope and provenance

The physical limit concerns a sequence of feasible designs. The grid used in (2) optimizes only the residual cell. Sections 5–7 of the cited proposal give the lower bound $1+\inf_M r_M$ by removing and rounding the forward correction, and Sections 8–9 give the matching upper bound by inserting a peak. No optimality for an individual physical $N$ follows here. The positive-reflection question is the new one in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3454) and is distinct from the efficiency question in [Seoane Souto, Leijnse and Schrade](https://arxiv.org/abs/2205.04469).

The auxiliary-function method is in the tradition of [Cohn and Kumar](https://arxiv.org/abs/math/0607446). The contribution here is a sign proof for the interval averages and its use through the translated test in a one-sided problem. No uniqueness or priority claim is made for the general interpolation technique.
