# Angular test using an inverse weight

Use the setup and scalar constant of [proof.md](proof.md). This result does not require separated spatial classes.

## 1. Statement

Work over $\mathbb F=\mathbb C$ or, if $A$ is real in a fixed basis, $\mathbb F=\mathbb R$. Write $e=2,1$ respectively. At each point with positive density decompose $A(x)/\rho(x)$ into rank-one projectors by a probability measure $\mu_x$ on the projective space of $\mathbb F^n$. For instance use the normalized orbital row of each occupied spin channel with weight given by that channel's share of the density, or use spectral projectors split in a measurable orthonormal basis. Define
$$
 \mu=\frac1n\int\rho(x)\mu_x\,dx,\qquad
 \int P\,d\mu(P)=I/n.
$$
For $Z$ a Haar ray, $P_Z$ denotes its projector. For each real-valued linear observable $l(P)=\operatorname{tr}(H P)$ with traceless Hermitian (real symmetric) $H$, require
$$
 \int l(P)^2\,d\mu\le (1+\Delta)\,\mathbb E l(P_Z)^2. \tag{7}
$$
This is one matrix eigenvalue test, of size $n^2-1$ or $n(n+1)/2-1$. The Haar variance is $2\operatorname{tr}(H^2)/(n(en+2))$. In particular a projective 2-design meets (7) with $\Delta=0$.

Then $D_{\rm tr}(A)\le C_1\int\rho^{4/3}$ in each row of the table. In fact the proof gives a strictly smaller constant on these subclasses.

| Field | Occupied rank | Allowed $\Delta$ | Shift $b$ used below |
|---|---:|---:|---:|
| complex | 3 | $1/25$ | $0$ |
| real | 3 | $1/25$ | $2/25$ |
| real | 4 | $1/200$ | $229/5000$ |

Weights in (7) are by electron mass, with no restriction on spatial anisotropy. For example a single spin channel can realize the Haar angular law by any measurable map pushing $\rho\,dx/n$ to Haar measure, using the normalized directions times $\sqrt\rho$ as orbital rows. The first moment ensures orthonormality. A finite example in complex dimension three is given by weighting the three coordinate rays together by $1/4$, and together by $3/4$ the rays of $(1,\omega^j,\omega^k)/\sqrt3$ with $0\le j,k<3$ and $\omega^3=1$, $\omega\ne1$, uniformly in each group. The second tensor moment equals the Haar one by phase averaging. This example need not be a third design.

## 2. The scalar tests and their actual masses

Put $u=\operatorname{tr}(P_Z P)$ for a fixed rank-one $P$. Its law in $Z$ is beta with parameters $e/2,e(n-1)/2$ by normalizing independent real or complex Gaussians. Its moments are
$$
 M_k=\prod_{j=0}^{k-1}\frac{e+2j}{en+2j},\qquad
 A_{jk}=\mathbb E[(u+b)^j u^k].
$$
Use $F(u)=(u+b)^3/A_{30}$. Form
$$
 Y_Z(x)=\rho(x)\int F(\operatorname{tr}(P_ZP))\,d\mu_x(P),\qquad
 m(Z)=\frac1n\int Y_Z(x)dx,\qquad g(Z)=1+\tfrac23(m(Z)-1).
$$
The mass $n m(Z)$ can depend on $Z$. We have $m^{2/3}\le g$ and $g\ge1/3$. By the scalar estimate and Jensen,
$$
 \mathbb E\frac{D(Y_Z)}{g(Z)}
 \le C_1 n^{2/3}\,\frac{A_{40}}{A_{30}^{4/3}}\int\rho^{4/3}. \tag{8}
$$
Thus there is no assumption of a constant third moment in this step.

## 3. Weighted lower estimate

Let $H_j$ be a real Hilbert–Schmidt orthonormal basis of the traceless matrices of the indicated field. For $c^2=n(en+2)/2$, use $\phi_0=1$ and $\phi_j(P)=c\operatorname{tr}(H_jP)$. They are orthonormal in Haar measure by the variance formula. The zonal kernel $F$ maps a linear coordinate to $\lambda_1$ times itself, for
$$
 \lambda_1=\frac{A_{31}/A_{30}-1/n}{1-1/n}.
$$
Indeed the conditional mean of $P_Z$ given $u$ is $uP+(1-u)(I-P)/(n-1)$ by invariance. Consequently $\mathbb E Y_Z=\rho$ and $\mathbb E\phi_j(P_Z) Y_Z=c\lambda_1\operatorname{tr}(H_j A)$ for $j\ge1$.

We also need the Gram matrix with weight $g$. For any traceless $H$ one has
$$
 \mathbb E m(Z)l(P_Z)^2
 =\mathbb E l(P_Z)^2+\lambda_2\left(\int l(P)^2d\mu-\mathbb E l(P_Z)^2\right), \tag{9}
$$
where
$$
 \lambda_2=\mathbb E F(u)\left[u^2-
 \frac{2+4/e}{n-1}u(1-u)+
 \frac{1+2/e}{(n-1)(n-1+2/e)}(1-u)^2\right].
$$

Here is a derivation. In coordinates adapted to $P$ write $H$ with upper entry $a$, lower block $D$ and off-diagonal column $v$. Write $r=\operatorname{tr}(P H^2)$. Then $\|v\|^2=r-a^2$, $\operatorname{tr}D=-a$, $\operatorname{tr}D^2=\operatorname{tr}H^2+a^2-2r$. Given $u$ use the unit representative $(\sqrt u,\sqrt{1-u}\,w)$ with uniform $w$ of dimension $n-1$. In the conditional second moment of $l$, the terms are
$$
 u^2 a^2-\frac{2u(1-u)a^2}{n-1}
 +\frac{(1-u)^2(a^2+(2/e)\operatorname{tr}D^2)}{(n-1)(n-1+2/e)}
 +\frac{4u(1-u)\|v\|^2}{e(n-1)} .
$$
The second moment of a quadratic form in $w$ follows by diagonalization and the first two beta moments. The coefficient of $a^2$ gives the bracket defining $\lambda_2$. All other terms are constant or linear in $P$ and thus have the same mean under $\mu$ and Haar. Subtraction proves (9).

The constant and linear blocks remain orthogonal with weight $g$ by the first moment of $\mu$. Since the three $\lambda_2$ are positive, (7) and (9) show
$$
 \mathbb E\,g\,\phi\phi^{\mathsf T}\ \le\ (1+\tfrac23\lambda_2\Delta)I .
$$
Apply the Hilbert-space Bessel bound with scalar functions $\sqrt g\,\phi_j$ to the Coulomb-space vector $Y_Z/\sqrt g$. Equivalently take the adjoint norm of the map with these columns. This gives
$$
 (1+\tfrac23\lambda_2\Delta)\mathbb E\frac{D(Y_Z)}{g}
 \ge D(\rho)+c^2\lambda_1^2\sum_{j\ge1}D(\operatorname{tr}(H_j A)).
$$
All fields are bounded in absolute value by constants times $\rho$, so the Hilbert integrals are legitimate. In each row $c^2\lambda_1^2\ge n$. Since the identity coordinate of $A$ is $\rho/\sqrt n$, the right side is at least $nD_{\rm tr}(A)$. Together with (8) the factor relative to $C_1$ is at most
$$
 (1+\tfrac23\lambda_2\Delta)\frac{A_{40}}{n^{1/3} A_{30}^{4/3}} < 1. \tag{10}
$$
All comparisons are rational after cubing. The three $\lambda_2$ in order are $1/7$, $49000/237941$, $309687500/1731594677$. The cubes of the last fraction in (10), before the Gram factor, are respectively $80/81$, less than $983/1000$, and less than $999/1000$ (use the exact moments for (10)). See [check.py](check.py).

## 4. A sharp obstruction to the same test in complex rank four

Consider a Haar angular input and **any** nonnegative scalar profile $F(u)$ of unit Haar mean depending only on the overlap. In the constant-and-linear Bessel proof just given, $m=g=1$ everywhere. To meet both budgets we require
$$
 |(\mathbb E u F-1/n)/(1-1/n)|\ge1/\sqrt{n+1},
 \qquad \mathbb E F^{4/3}\le n^{1/3}.
$$
For $n=4$ the negative option is impossible since $uF\ge0$. Thus $\mathbb E uF\ge R=(1+3/\sqrt5)/4$. Put $l=7(1-R)/3$, $a=1-l>0$. Hölder gives
$$
 R-a\le\mathbb E (u-a)_+ F
 \le(\mathbb E(u-a)_+^4)^{1/4}(\mathbb E F^{4/3})^{3/4}.
$$
Under $\mathrm{Beta}(1,3)$ the fourth moment here is $l^7/35$. Equality throughout is attained by the normalized $(u-a)_+^3$ since its weighted mean of $u$ is $a+4l/7=R$. But $35(R-a)^4/l^7>4$, already by replacing $R$ in the simplified expression $35(4/7)^4/l^3$ by the smaller rational $117/200$. Thus even an optimized nonnegative overlap profile fails the second budget. This excludes the specified projection proof in complex rank four. It gives no counterexample to the exchange conjecture and does not exclude retaining higher harmonics, nonzonal tests or other decompositions.
