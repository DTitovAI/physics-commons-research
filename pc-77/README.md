# Four irregular pulsar timing windows give sharp bounds on secular spin curvature

**Denis Titov · Physics Commons PC-77 · partial result · 3 December 2026**

Four cubic fits to pulse phase can bound the constant part of the spin-frequency curvature during an interval between glitches, even if the number of recovery timescales is unknown. The bounds below are exact for the specified model. Both endpoints have explicit recovery spectra. A synthetic example has four positive measured curvatures and permits secular curvatures of either sign.

## Observable and assumptions

Measure time from one reference epoch. On an interval with no new glitch assume the pulse phase satisfies
$$\phi'''(t)=C+\int_{\lambda_-}^{\lambda_+}e^{-\lambda t}\,dB(\lambda),\qquad 0<\lambda_-<\lambda_+<\infty,$$
where $B$ is a finite nonnegative measure and $C$ is constant. A positive decaying increment $dA(\lambda)e^{-\lambda t}$ in the spin frequency $\nu=\phi'$ contributes $dB=\lambda^2dA$. For given secular reference values of frequency and spin-down, multiply the final interval by $\nu_{\rm ref}/\dot\nu_{\rm ref}^2$ to bound their secular braking index. The interpretation of $C$ is conditional on these assumptions. Long-term changes across glitches, signed recoveries, time-dependent torques and unmodelled timing noise require additional information.

Take four ordered, disjoint timing windows with a positive gap between successive windows. Each has at least four distinct epochs and positive least-squares weights. Fit a cubic to phase in each window and report six times its leading coefficient, $y_0,\ldots,y_3$. Each window may have its own width, cadence and weights. A quadratic timing polynomial has no effect. The treatment of noise below allows correlated errors in the four reported values. The phase fits themselves use diagonal weights.

## Reduction to two moments

There is a known probability measure $\pi_i$ on window $i$ with
$$K_i(\lambda)=\int e^{-\lambda t}d\pi_i(t),\qquad y_i=C+\int K_i(\lambda)dB(\lambda).$$
To see this, use the Vandermonde design with columns $1,t,t^2,t^3$. By Cramer's rule and Cauchy–Binet the fitted leading coefficient is a weighted mean of third divided differences over four distinct design epochs. The weights are proportional to the product of the four observation weights times the square of the Vandermonde determinant. For each tuple, the Hermite–Genocchi formula expresses six times the divided difference as the mean of $\phi'''(\sum_{j=1}^4\xi_jt_j)$ with $\xi$ uniform on the simplex. Mixing these positive measures proves the representation. The kernels are computable directly by fitting the phase $-e^{-\lambda t}/\lambda^3$ at the measured epochs. At rate zero all kernels equal one. [Polynomial differentiation and discrete smoothing](https://arxiv.org/abs/1102.5219)

Write $h_i=K_i-K_{i+1}>0$ for $i=0,1,2$. A feasible zero first gap requires all four fits equal, $B=0$, and $C=y_0$. A negative first gap is impossible. For $g=y_0-y_1>0$ set
$$u=h_1/h_0,\quad v=h_2/h_0,\quad w=K_0/h_0,\qquad dP=h_0\,dB/g.$$
Then $P$ is a probability measure with
$$m=E_P u=(y_1-y_2)/g,\qquad s=E_P v=(y_2-y_3)/g,\qquad C=y_0-gE_P w.$$
Conversely each such $P$ defines a finite recovery spectrum $dB=g\,dP/h_0$.

**Kernel geometry.** The variable $u$ is strictly decreasing in rate. Set $a=u(\lambda_+)$ and $b=u(\lambda_-)$. On $[a,b]$ define $V(u)=v$ and $W(u)=w$. In increasing $u$ the successive evaluation determinants for $1,u,V,W$ are positive, including the confluent determinants with ordered derivative columns. In particular $V$ is strictly convex.

Here are details for arbitrary window designs. An evaluation determinant of the first $j$ kernels is the integral of $\det(e^{-\lambda_l t_i})$ against their $j$ independent window measures. Ordered, separated windows imply $t_0<\cdots<t_{j-1}$ for every tuple. The integrand has fixed nonzero sign, also when consecutive columns coalesce to rate derivatives. Indeed the resulting functions of time are exponentials times successive powers of $t$. A nonzero combination with total multiplicity $j$ has at most $j-1$ real zeros. Multiply by the inverse of the first exponential and differentiate to reduce total multiplicity by one, then use Rolle's theorem inductively. Continuity gives the fixed sign. For the first $j$ gaps, append a zero-rate column to the first $j+1$ kernel rows and subtract successive rows. Expansion on the constant zero-rate column gives the gap determinant up to a fixed sign. For all three gaps followed by $K_0$, the four rows are a nonsingular constant transformation of the four kernel rows. Division of the columns by $h_0>0$ preserves confluent signs up to positive factors by the product rule.

To fix all orientations, contract each window measure to a point at $T+iH$, $H>0$, by linear interpolation of its time coordinate. Strict chronological ordering holds throughout. None of the preceding determinants vanishes, so their signs agree with those of this point design. There $u=e^{-\lambda H}$, $V=u^2$ and $W=1/(1-u)$. The nonzero derivative of $u$ follows from the two-row confluent determinant. Changing to increasing $u$ gives the claimed orientation.

## Feasibility and exact endpoints

The data are feasible precisely when $a\le m\le b$ and
$$V(m)\le s\le V(a)+(V(b)-V(a))(m-a)/(b-a).$$
The lower bound is Jensen's inequality and the upper bound uses the endpoint chord. Both are attainable, and their mixtures at fixed mean attain the whole range. For interior data, let $P_L$ have support $\{a,\xi\}$, $m<\xi<b$, and $P_R$ support $\{\eta,b\}$, $a<\eta<m$. The atomic weights are fixed by mean $m$. The second moment fixes the interior nodes uniquely through
$$\frac{V(\xi)-V(a)}{\xi-a}=\frac{s-V(a)}{m-a},\qquad
\frac{V(b)-V(\eta)}{b-\eta}=\frac{V(b)-s}{b-m}.$$
The secants are strictly increasing. The full interval of secular curvature is
$$\boxed{\,y_0-gE_{P_R}W\ \le C\le\ y_0-gE_{P_L}W\,}.$$

For the lower envelope of $W$, interpolate it in the span of $1,u,V$ at $a$ and to first order at $\xi$. The four-row determinant with columns at $a,\xi,\xi$ (derivative) and the test point has the sign of $(u-a)(u-\xi)^2$. Its three-row denominator is positive. Consequently the interpolant is below $W$ everywhere. Interpolation at $\eta$ (value and derivative) and $b$ gives an upper envelope with remainder of sign $(u-\eta)^2(u-b)$. Integrating proves both extrema. Mixtures of the two matching spectra attain every intermediate $C$. On $s=V(m)$ the unique law is a point mass at $m$. On the endpoint chord use the two endpoints, with a single law at a boundary mean. These arguments are an application of classical principal representations of Chebyshev moment spaces. [Dette and Schorning](https://arxiv.org/abs/1306.4872)

**Sensitivity to the rate cutoff.** For equally translated designs, $K_i=K_0e^{-i\lambda H}$ and the point-design formulas for $u,V,W$ still hold. Fix $a<m<1$ and $m^2<s<(a+1)m-a$. As $b$ tends to one, the upper principal law places mass $(s-m^2)/(b^2-2bm+s)$ at $b$, with positive limit. Thus its expectation of $1/(1-u)$ diverges. With arbitrarily slow positive recoveries the four observations in this interior regime give no finite lower bound on $C$.

## Errors in the measured coefficients

For either interior extremizer take its edge rate $e$ and interior rate $d$. Determine a row vector $z$ from
$$z\cdot{\bf1}=1,\quad z\cdot K(e)=z\cdot K(d)=z\cdot K'(d)=0.$$
The kernel determinant with rate zero and these three interpolation conditions is nonsingular. The function $z\cdot K$ is positive at zero and has at most three roots counted with multiplicity, by the same kernel determinants. It changes sign at the edge and has a double root at $d$. In the allowed interval it is nonpositive for the lower extremizer ($e=\lambda_-$) and nonnegative for the upper ($e=\lambda_+$). Thus $z_L\cdot y\le C\le z_U\cdot y$ for every admissible spectrum. Equality holds for each corresponding exact-data extremizer. If measurements $\hat y_i$ have simultaneous deterministic errors at most $\epsilon_i$, valid outer endpoints are
$$z_L\cdot\hat y-\sum_i|z_{L,i}|\epsilon_i,\qquad z_U\cdot\hat y+\sum_i|z_{U,i}|\epsilon_i.$$
Any interior node in the supported rate range supplies the same sign guarantees, including when exact-data inversion of the reported central values fails. The outer interval need not be sharp for noisy data.

## Reproduction and interpretation

Run **python recovery.py** from this directory with NumPy and SciPy. [Code](recovery.py) · [Output](checks.json) · [Research log and prior work](log.md)

The irregular-design example gives fits $(4.421425,2.255658,1.143442,0.574491)$ in common curvature units. The sharp secular interval is $[-0.9560751,0.0926116]$. Each endpoint exactly reproduces the four fits within the precision of the calculation. A separate linear program on a grid of 801 rates gives $[-0.9560702,0.0926094]$. The box-error factors are 55.76 and 10.90 times a common absolute fit error. A second control reconstructs the 27-day recovery from phases generated from a published parametrization of PSR J0537−6910. The underlying photon arrival times are outside this analysis. [Ferdman et al.](https://arxiv.org/abs/1708.08876)
