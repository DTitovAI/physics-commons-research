# Uniform convexity of the Wright period up to α = 3.5

Denis Titov (DTitovAI), independent researcher. A computer-assisted partial result for Physics Commons PC-706.

For the unit-delay equation $y'(t)=-\alpha y(t-1)(1+y(t))$, let $L(\alpha)$ denote the least period of the unique slowly oscillating orbit above $-1$. For **every** $\pi/2<\alpha\le 3.5$ we obtain
$$L'(\alpha)>0,\qquad L''(\alpha)>4/5.$$
The certificate controls both derivatives across the full interval, including the approach to the Hopf bifurcation. It gives an explicit quadratic lower bound for $L$ and the right-hand derivatives at $\pi/2$. The global monotonicity conjecture for all $\alpha>\pi/2$ remains open. [Proof](period-curvature.md) · [Physics Commons issue 148](https://github.com/OpenRSI-Foundation/physics-commons/issues/148) · [Jaquette, Conjecture 7.1](https://arxiv.org/abs/1801.09806)

## Reproducing the current result

Use Python 3.12 with assertions enabled. Run these commands in the directory containing this file.

~~~sh
python -m pip install python-flint==0.9.0 numpy==2.3.5 scipy==1.18.1
python -B frequency.py --jobs 6
python -B time_derivatives.py
~~~

The first command after installation verifies 1,638 regular frequency cells and a separate analytic chart at zero amplitude. It checks the infinite Fourier tail, two derivatives, the target bound and all parameter overlaps. The second integrates the delay equation and two sensitivity equations directly in time at five parameter values, and checks the derivatives against five-point differences. [Interval certificate output](curvature_certificate.json) · [Time-domain control](derivative_crosscheck.json)

The registered V1 checker accepts a Lean proof of the full, unbounded conjecture. It returned the recorded verdict on this finite-interval submission. [Official output](check_output.txt) · [Official checker package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000706)

## Earlier amplitude continuation through 2.002

For the unit-delay equation $y'(t)=-\alpha y(t-1)(1+y(t))$, let $L(\alpha)$ denote the least period of the slowly oscillating orbit above $-1$. **For every $\pi/2<\alpha_1<\alpha_2\le 2.002$, one has $L(\alpha_1)<L(\alpha_2)$.** On $[1.577,2.002]$ the proof actually gives $dL/d\alpha>0$. The global assertion for all $\alpha>\pi/2$ remains open. The published near-Hopf result extends to $\pi/2+0.006830\simeq1.5776263$. We use that result on the left and prove the derivative signs over five overlapping intervals by validated continuation in Fourier space. Jaquette's uniqueness theorem identifies the orbit across these intervals. [Van den Berg and Jaquette](https://arxiv.org/abs/1704.00029) · [Jaquette, Theorem 1.1 and Conjecture 7.1](https://arxiv.org/abs/1801.09806) · [Balázs and Röst, §4.1, Theorem 14](https://www.math.u-szeged.hu/~balazsi/articles/BalazsRost2020.pdf)

### Reproducing the amplitude certificate

Use Python 3.12 with python-flint 0.9.0, NumPy 2.3.5 and SciPy 1.18.1. Run from this directory with Python assertions enabled.

~~~sh
python -m pip install python-flint==0.9.0 numpy==2.3.5 scipy==1.18.1
python -B certify.py --jobs 4
python -B crosscheck.py
~~~

The first script checks 2,525 amplitude cells with 100-bit Arb real and complex balls. The parameter endpoints and their overlaps are verified against exact rational numbers. The second script independently integrates the delay equation from a constant history and compares the periods at three parameter values. It serves as a numerical control. Outputs are in [verification.json](verification.json) and [crosscheck.json](crosscheck.json).

| Proved parameter interval | Number of cells | Fourier cutoff | Lower bound on $\alpha'(r)$ | Upper bound on $\omega'(r)$ | Upper bound on contraction |
|---|---:|---:|---:|---:|---:|
| [1.577, 1.674] | 266 | 10 | 0.108 | −0.026 | 0.331 |
| [1.673, 1.752] | 211 | 12 | 0.460 | −0.150 | 0.381 |
| [1.751, 1.852] | 476 | 15 | 0.688 | −0.261 | 0.367 |
| [1.851, 1.924] | 551 | 18 | 0.790 | −0.398 | 0.416 |
| [1.923, 2.002] | 1,021 | 20 | 0.947 | −0.533 | 0.389 |

The official V1 checker accepts a Lean proof of a single statement quantified over *all* parameters. Our submission consists of the bounded-interval proof and its executable interval certificate. Running the unmodified official checker on these materials gives [check_output.txt](check_output.txt). There is no formal Lean verdict on the finite interval. [Physics Commons PC-706](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-706) · [Official checker package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000706)

## Equations, phase and mean

Set $y(t)=r u(\omega t)$, with $u(\theta)=\sum_k u_k e^{ik\theta}$, $u_{-k}=\overline{u_k}$, $u_0=0$, $u_1=u_{-1}=1$ and $r>0$. The first mode fixes phase and amplitude. Define $\tau=\omega/\alpha$ and $(E_\omega u)_k=e^{-ik\omega}u_k$. The real unknowns are $\tau,\omega$ and the real and imaginary parts of $u_k$ for $k\ge2$. On positive modes solve

$$F_k(x,r)=\tau u_k+\frac{(E_\omega u)_k+r((E_\omega u)*u)_k}{ik}=0,\qquad k\ge1.$$

The star denotes discrete convolution. A solution of these equations has absolutely summable Fourier derivative. Transforming the nonzero modes back gives $y'=-\alpha(1+y)y(t-1)+C$ for a constant $C$. If $C\ne0$, every zero of $1+y$ would be a simple crossing in the same direction, impossible on a circle. If $C=0$, the linear ODE for $1+y$ forces a solution reaching zero to vanish identically, contradicting the nonzero first harmonic. Since $y$ has zero mean, $1+y$ is therefore positive. Integrating $y'/(1+y)$ over a period gives $C\int dt/(1+y)=0$ and recovers the zero mode. The first harmonic also ensures that the period $2\pi/\omega$ is the least positive period.

## Weighted spaces and the inverse

For a complex number use $|z|_* = |\Re z|+|\Im z|$ and write $|c|_j=\sum_{k\ne0}|k|^j|c_k|_*$ on signed modes. The domain norm is $|\delta\tau|+|\delta\omega|+|v|_1$ on variations $v$ supported on $|k|\ge2$. The range norm has weight 1 on each coordinate of mode 1 and weight $2k$ on each coordinate of positive modes $k\ge2$. Multiplication is submultiplicative in $|\cdot|_*$. Every phase rotation has norm at most $s=3/2$. Division by $ik$ followed by positive-mode projection maps real symmetric sequences from $|\cdot|_0$ into the range with norm at most one. A shift by $\delta\omega$ changes a single phase by at most $s|k|\,|\delta\omega|$ in this norm.

These estimates make $F$ continuously differentiable on the weighted space. In the frequency column, differentiating the shift on a fixed $u$ is justified by dominated convergence with summable majorant $s|k u_k|_*$. The shift in the columns acting on $v$ varies continuously in operator norm after the division by $ik$. The convolution products obey $|a*b|_0\le |a|_0|b|_0$ (including a possible zero mode before taking the projection).

At a finite centre $(\bar x,r_0)$ of cutoff $N$, take $A$ equal to the true inverse of the real finite Jacobian $J$ on modes through $N$, and $1/\bar\tau$ times the identity on the tail. Arb encloses $J^{-1}$ and the program bounds the weighted column norm $M=\|A\|$ from above. The IEEE numbers proposing $\bar x$ are exact dyadic centres for the verification. Floating numerical root finding supplies no acceptance tests.

The residual $Y_0=\|AF(\bar x,r_0)\|$ has support through $2N$. For $Z_0=\|I-A D_xF(\bar x,r_0)\|$, the finite input columns have zero defect on the low output block. The program enumerates their tail defects and all input columns $N<j\le2N$ including their couplings up to $3N$. An input at $j>2N$ has only tail output after the diagonal cancels. Its defect, divided by its input norm, is bounded by

$$\frac{s}{\bar\tau(2N+1)}(1+2r_0|\bar u|_0).$$

Indeed the integrated shift contributes its zeroth norm and the two integrated convolutions contribute at most $2sr_0|\bar u|_0$ times the input zeroth norm. The input first norm contains the factor $j$. Thus infinitely many omitted Fourier modes are included in $Z_0$.

## Tubes and derivative enclosures

With half-width $d$, put $z=-J^{-1}(F_r)_{\le N}$ extended by zero, and $P(r)=\bar x+(r-r_0)z$. We use $z_m$ for its Fourier component. Direct finite interval convolution on $|r-r_0|\le d$ gives an upper bound $Y_t$ for $\|A[D_xF(P(r),r)z+F_r(P(r),r)]\|$. Consequently $Y=Y_0+dY_t$ bounds the residual along the predictor. Choose a ball of radius $E$, the upward-rounded value of $2Y/(1-Z_0)$, about each $P(r)$.

Here is the estimate for the change in Jacobian used both for contraction and for the derivative. Let the base Fourier norms be $U_j=|u|_j$ for $j=0,1,2$. Bound changes in the scalars by $t=|\delta\tau|$, $w=|\delta\omega|$, $h=|\delta r|$, and changes in the Fourier vector by $v_0,v_1$ in the two norms. Take $p\ge|r_{\rm new}|$. An upper bound $\Delta$ for $\|D_xF_{\rm new}-D_xF_{\rm base}\|$ is the maximum of

$$
\begin{aligned}
&v_1,\\
&s(wU_2+v_1)[1+p(U_0+v_0)]+psU_1v_0+hsU_1U_0,\\
&t+sw+ps[w(U_0+v_0)+2v_0+wU_1]+2hsU_0.
\end{aligned}
$$

The rows bound, respectively, the $\tau$ column, the $\omega$ column and the mode columns. For example the difference of $\partial_\omega E_\omega u$ is bounded in zeroth norm by $s(w U_2+v_1)$. Its convolution is first paired with the new $u$, then the base derivative is paired with the difference of $u$. For the mode columns apply the same expansion to $(E_\omega v)*u+(E_\omega u)*v$ with $|v|_0\le|v|_1=1$. Only the chosen finite base needs a second weighted norm.

Around $\bar x$ we use $t=d|z_\tau|+E$, $w=d|z_\omega|+E$, $v_j=d|z_m|_j+E$ for $j=0,1$, $h=d$, $p=r_0+d$. The program checks $Z=Z_0+M\Delta<1$ and $Y+ZE<E$. The fixed point of $x\mapsto x-AF(x,r)$ in the ball is a genuine zero, since $A$ is invertible. The inverse of $AD_xF$ has norm at most $(1-Z)^{-1}$. At the cell centre the distance to the solution is at most $R_c=Y_0/(1-Z)$. Consecutive centres within a block are separated by $d$. We verify that the norm distance from the previous predictor to the new centre plus the new $R_c$ is strictly smaller than the previous $E$. This gives the same solution at the junction. Strict inequalities and the implicit function theorem continue the same smooth branch across each slab.

To bound the tangent at a true root $x(r)$ relative to $z$, reapply the Jacobian estimate with base $P(r)$, $U_j$ replaced by $\widetilde U_j=|\bar u|_j+d|z_m|_j$, $t=w=v_0=v_1=E$ and $h=0$. Call the result $\Delta_P$. Directly expanding $(E_\omega u)*u$ gives

$$\|F_r(x,r)-F_r(P,r)\|\le D_r=sE\{(1+\widetilde U_1)(\widetilde U_0+E)+\widetilde U_0\}.$$

The differentiated equation therefore yields

$$\|x'(r)-z\|\le [Y_t+M(\Delta_P\|z\|+D_r)]/(1-Z).$$

Applying these component enclosures in each cell gives $\omega'(r)<0$ and $\alpha'(r)=(\omega'\tau-\omega\tau')/\tau^2>0$, with $\omega,\tau>0$. Hence $d(2\pi/\omega)/d\alpha>0$.

## Identification and coverage

For the simpler cells, the higher harmonic has uniform norm less than one and its derivative has norm less than $\sqrt3$. The two zeroes of the leading $2\cos\theta$ can then move only within $\pi/6$ of $\pi/2$ and $3\pi/2$. Within each window the derivative has its required strict sign. The phase separation exceeds $2\pi/3$, and the certified $\omega<2\pi/3$ gives both physical phase lengths greater than one.

For other cells, we divide the phase circle into 64 closed intervals. At each midpoint we enclose the value and derivative of the centre polynomial, allowing errors of $U_1\pi/64$ and $U_2\pi/64$ across the phase cell and $d|z_m|_1+E$ for change of solution. All intervals with unresolved function sign form exactly two runs. Each run has opposite signs at its ends and strictly monotone function throughout. Both directed separations between zero runs exceed $\omega$. This proves slow oscillation at every amplitude covered.

Each block checks rational lower and upper endpoints in $\alpha$ by enclosing the exact solutions at its end centres. The intermediate value theorem fills these intervals. Uniqueness up to time translation makes $L$ agree across different cutoffs, and the first block overlaps the published theorem. This proves the assertion.

The Cooke transform also transports the improvement to each higher branch. A slow cycle of period $L$ gives $y((1+kL)t)$ at parameter $\alpha(1+kL)$, with period $L/(1+kL)$. Both expressions increase in $\alpha$ for integers $k\ge1$ on the certified interval. Since $L\to4$ at the Hopf point, this in particular covers $(\pi/2+2k\pi,\,2.002(1+4k)]$ on branch $k$. The transformation and its use near Hopf are due to earlier work. [Balázs and Röst](https://www.math.u-szeged.hu/~balazsi/articles/BalazsRost2020.pdf)
