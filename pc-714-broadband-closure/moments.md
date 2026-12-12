# What a bounded speed measurement can recover beyond all one-point moments

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Research draft for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Developed with OpenAI Codex. Mathematical review pending.

## 1. Experiment and conclusion

Use the unforced incompressible Navier–Stokes equations on the $2\pi$-periodic three-torus with normalized volume, $0<\nu\le10^{-6}$ and $T=1/4$. Let $P$ denote projection onto $|k|=1$, $Q=I-P$ on mean-zero velocities. Use translation-invariant laws of spatially mean-zero Leray–Hopf paths. The initial velocity is $a=b+h$ with $b=Pa$, $h=Qa$. Impose the same **resolved** data as in [issue 642, §§1–3](https://github.com/DTitovAI/physics-commons-research/blob/3cacb1b0a6171019ff57e3f63bd496949fb22437/pc-714-shell-minimax/proof.md):

$$
 \tfrac12\|b\|_2^2=3/4 \ \text{in each sample},\qquad
 \mathbb E\, b(s)\otimes b(s+r)
  =\tfrac12\operatorname{diag}(\cos r_3,\cos r_1,\cos r_2).
$$

Allow arbitrary additional divergence-free modes with $\|h\|_2\le\delta$ almost surely. Thus the high-to-resolved energy ratio is bounded by $f=2\delta^2/3$. The estimates above and below count energy relative to the resolved $3/4$. The optional centered class imposes $\mathbb E[h\mid b]=0$ as an $L^2$ vector. Independence is unnecessary. Translation invariance alone does not give this condition.

For the comparison of observations, take smooth initial samples with $\mathbb E\|a\|_{C^k}^p<\infty$ for every finite integer $k\ge0,p\ge1$. There are no prescribed common numerical bounds on these moments, on the peak speed or on the highest frequency. One can also restrict to samples that are trigonometric polynomials and paths that are classical on $[0,T]$. The upper bounds themselves work for general $L^2$ tails with $\mathbb E\|h\|_2^2\le\delta^2$.

Predict the mean of the net nonlinear energy leaving the unit shell by $T$,
$$
 F(u)=3/4-\tfrac12\|Pu(T)\|_2^2-\nu\int_0^T\|Pu(t)\|_2^2\,dt .
$$
This identity follows directly from the Fourier equation on the six unit modes, even for weak solutions. An observation is an exact ensemble statistic of the initial field. Write
$$
 R_\delta(O)=\inf_f\sup_\mu|f(O(\mu))-\mathbb E_\mu F(u)|.
$$
The infimum is over arbitrary scalar rules. Equivalently this is half the supremal gap between pairs with identical observations. Indeed any output costs at least half that gap on one member, and the midpoint of the infimum and supremum for each observed value attains this bound. The target is bounded by the energy inequality. The notation $R_\delta$ always uses the same class on both sides of any comparison.

Use the full initial two-point tensor $C(r)=\mathbb E[a(s)\otimes a(s+r)]$, including all frequencies. Consider extra observations

* $M=(\mathbb E\,a(0)^{\otimes n})_{n\ge1}$, the full sequence of single-position tensors of the unfiltered field,
* $m=\mathbb E|Pa(0)|^4$, a spatially filtered fourth moment,
* $B=\mathbb E\,(3-|a(0)|^2)_+^2$, an average of a bounded function of the local unfiltered speed, with $q_+=\max(q,0)$.

### Theorem A. A discontinuity at zero extra energy

For **every $\delta>0$**, for either centering convention,
$$
 R_\delta(C,M)=R_\delta(C)\ \ge R_2,\qquad
 (400/3)R_2>1.52850720 .
$$
Here $R_2$ is the earlier covariance-only risk at $\delta=0$. The equality holds as well if both sides also observe the entire initial law of $b$. In this latter version the displayed lower bound $R_2$ is omitted. In either version a fixed pair with nearly maximal gap can be approximated in mixture weight by a pair agreeing simultaneously in **every** single-position order. The two-point tensors of the new pair agree with each other. Their common value may differ from that of the starting pair.

At $\delta=0$, $M$ contains $m$, so $(400/3)R_0(C,M)<0.01558448$. The statement is about a supremum across allowed laws, with no assertion that the equality holds separately at each fixed observed $C$. It does not match the entire joint hierarchy at multiple positions. Equality of all local moments need not give the local probability distribution under the stated assumptions.

### Theorem B. Stable prediction from a single scalar

In raw energy units put $L(q)=c_\nu(27/2-4q)+d_\nu$, with the optimal coefficients from issue 642. Its baseline error $R_4$ has $(400/3)R_4<0.01558448$. For either input, the error of this explicit rule is at most $R_4$ plus the corresponding entry in the table.

| Extra input | Arbitrary high modes | Conditionally centered high modes |
|---|---:|---:|
| $m$ | $0.301\delta+0.5\delta^2$ | $5.5\delta^2$ |
| $B$ | $0.415\delta+0.87\delta^2$ | $5.87\delta^2$ |

The fixed rational coefficients $c=0.007675965$, $d=0.000001174$ work with the same table and baseline error below $0.015594$ percentage points. An absolute measurement error $\eta$ in the supplied scalar costs at most $4(0.007676)\eta$ additional raw units. In particular, for $f=10^{-4}$, the bounded observable has error below $0.711$ percentage points for arbitrary phases and $0.133$ in the centered class. Compared to the optimal worst-case risk from $C,M$, the respective guarantees improve by factors above 2 and 11. These conservative factors are lower bounds on a ratio of worst-case errors. No optimality for the clipped rule is asserted.

### Theorem C. The exponents for the filtered input are necessary

For arbitrary high modes,
$$
 R_\delta(C,m)\ \ge R_4+0.147\delta .
$$
In the centered class,
$$
 R_\delta(C,m)\ \ge R_4+0.012\delta^2.
$$
One can add $M$ to both lower bounds for $\delta>0$ by the same construction as in Theorem A. A separate pair agreeing even on the full single-position velocity distribution, the law of $b$ and $C$ has half-gap above $0.18\delta$ for $\delta>0$ without centering. The last assertion is a lower bound relative to zero error at $\delta=0$ when the law of $b$ is given.

## 2. Proof of Theorem A

### Growing moments at fixed Fourier power

Take a unit vector $d$ parallel to a nonzero rational vector, and any nonzero integer vector $q\perp d$. Put $\xi=q\cdot s+\Theta$ with $\Theta$ independent and uniform on a period. Use either of two scalar signals
$$
 W_N=(2/N)^{1/2}\sum_{k=N+1}^{2N}\cos(k\xi),\qquad
 Z_N=(2/N)^{1/2}\sum_{k=N+1}^{2N}\epsilon_k\cos(k\xi)
$$
with independent fair signs in $Z_N$, independent of the phase. Both have spatial squared norm exactly one, zero spatial mean and the same two-point tensor after multiplication by $d$. No unit frequency occurs. Multiply either signal by one more independent fair sign, so that all odd moments vanish. In what follows both use this convention.

At any fixed position, for $j\ge2$,
$$
 D_j(N)=\mathbb E W_N^{2j}-\mathbb E Z_N^{2j}\ge c_j N^{j-1}
$$
for all sufficiently large $N$, with $c_j>0$. Indeed on $|\xi|\le 1/(4N)$ modulo a period every cosine is at least $1/2$. Meanwhile the conditional moment generating function of $Z_N$ is bounded by $\exp(t^2)$, using $\cosh x\le\exp(x^2/2)$. This gives a fixed tail bound and all fixed-order moments bounded uniformly in $N$. Equivalently expand the products of independent signs. Also $\mathbb E|W_N|^{2j}\le(2N)^{j-1}$ by the supremum and second moment. In particular all these quantities are finite for each $N$.

### A correction changing just the next tensor

For each signal use the same independent, randomly translated, uniformly cyclically selected single shear $b$ with squared amplitudes $(3,0,0)$ and its cyclic images. It satisfies all the resolved constraints. Set
$$
 h=\delta\sqrt{i/j}\ d W_N \quad\text{or}\quad
 h=\delta\sqrt{i/j}\ d Z_N,\qquad 0\le i\le j .
$$
This is a pair of homogeneous, conditionally centered laws with the same $C$ and the same law of $b$. Each sample depends on at most two spatial coordinates in a suitable basis. The resulting flows are smooth: if the frequency span has rank two, the in-plane velocity evolves by two-dimensional incompressible Navier–Stokes on the associated planar lattice torus, and the normal component is a linear advected heat scalar. Rank one gives the shear reduction directly. Thus the construction also works in the classical-path restriction.

Let $D_i$ here denote the **signed law** of the first path minus the second for this choice of $i$ (distinct from the scalar difference $D_j(N)$). In
$$
 \Gamma_{j,d,N}=\sum_{i=0}^j(-1)^{j-i}\binom ji D_i
$$
all one-point moments of orders below $2j$ vanish. For even order $2r$, expansion of the initial tensor gives a polynomial in $i$ of degree at most $r$ since odd signal powers vanish. Finite differences kill degrees below $j$. The only surviving term at order $2j$ is
$$
 \frac{j!}{j^j}\delta^{2j}D_j(N)\ d^{\otimes 2j}.
$$
Every signed law here is a difference of positive mixtures of equal mass, with the roles exchanged for each negative coefficient. The positive mass before scaling can be taken to be $2^j$. The two sides separately satisfy all normalized class restrictions after division by their mass. They have identical $C$ and identical resolved-field distributions. Their odd full-field moments vanish by independent sign symmetry of both ingredients.

### Matching all orders in the same pair

Start with any two admissible path laws matching $C$, and any of the indicated additional resolved information. On each side mix the path equally with $u(t,x)\mapsto-u(t,-x)$. This preserves $F$, the prescribed resolved covariance, energy and any conditional centering. Both transformed observations still match, even if the common $C$ was not reflection symmetric. Odd one-point tensors vanish. For the present class the law of $b$ itself is invariant under this inversion by independent uniform spatial phase averaging. Alternatively, one can start the approximation with the already symmetrized pair. 

Proceed in order $2j=4,6,\ldots$ on **unnormalized** measures of equal mass. Write the required tensor correction as a finite sum of powers $d^{\otimes 2j}$ with real coefficients. They span the symmetric tensors because a homogeneous polynomial vanishing on the dense set of rational directions vanishes everywhere. Choose the directions from a fixed finite basis at each order. For each direction add the scaled correction just constructed, swapping the positive measures if required. Its mass on each side is $O_j(N^{1-j})$ for fixed discrepancy and fixed $\delta>0$. It fixes that order exactly while preserving every lower order and the equality of the two covariances. It also preserves equality of the two resolved laws whenever imposed. The corrected tensor at the current order may be large but is finite.

For any $\varepsilon>0$, choose the block frequency at stage $j$ so the total new mass on each side is at most $\varepsilon 2^{-j}$. Also require its contribution to each initial $C^k$ norm to power $p$, for $0\le k\le j$, $1\le p\le j$ and $1-j+(k+1/2)p<0$, to be at most $2^{-j}$. These finitely many conditions are feasible since the unscaled samples have norm $O_{j,k}(1+N^{k+1/2})$ for the finitely many fixed directions. Every fixed $(k,p)$ is eventually covered. Thus the positive series of laws has all the required finite integrals. Every fixed moment equality persists in the limit by absolute integrability. Normalize by the common total mass. All constraints are preserved under these mixtures, including conditional centering, expressed by integration against bounded functions of $b$.

The expected transfers change by $O_\delta(\varepsilon)$ because the target is bounded uniformly on the entire class. Equivalently the final laws contain the original symmetrized laws with weights at least $1/(1+\varepsilon)$. Send $\varepsilon$ to zero in the pairwise characterization of risk. This proves the equality. The no-tail pair from issue 642, equal amplitudes versus the three single shears, proves the displayed lower bound. As a concrete consequence, for arbitrarily small positive tail budgets there are pairs matching all the specified observations with a transfer gap greater than **3.057 percentage points**. The lower endpoint $2(1.52850720)$ leaves positive room for the dilution.

The proof uses unbounded possible local speeds across the ensemble even though the energy of each sample is controlled. Under a common finite speed bound polynomials approximate the bounded observation uniformly on the range, so all one-point moments would recover its expectation. This explains why the absence of such a bound is material.

## 3. Proof of Theorem B

The estimates proved in [the stability argument](stability.md) imply that replacing the true mean transfer by the resolved-only one costs at most the first row. For the second, $b_i=r_i\sin(s_{i-1}+\theta_i)$ in cyclic indexing, $x_i=r_i^2$, $\sum x_i=3$, by the support of the covariance. Hence $|b|^2\le3$, $\mathbb E|b(0)|^2=3/2$ and
$$
 \phi(v)=(3-|v|^2)_+^2,\qquad \mathbb E\phi(b(0))=m .
$$
The function is continuously differentiable with $24$-Lipschitz gradient. Inside the ball the Hessian has radial eigenvalue $12|v|^2-12$ and tangential eigenvalues $4|v|^2-12$. Outside it vanishes. Split any line segment at the boundary. Thus the absolute first-order remainder is at most $12|h|^2$.

In the spatial pairing with $h$, only the high part of $\nabla\phi(b)=4|b|^2 b-12b$ contributes. The third harmonic of each component and its two mixed harmonics are orthogonal. Expanding $\sin^3$ and $\sin^2$ gives
$$
 \|Q(|b|^2 b)\|_2^2=
 \sum_i x_i^3/32+\sum_{i\ne j}x_i x_j^2/16
 =\sum_i x_i(6x_i-x_i^2)/32\le27/32.
$$
Here $Q$ on the product retains all frequencies above one without a solenoidal projection. By homogeneity, averaging the pointwise expectation equals taking the spatial average. Cauchy–Schwarz yields $|B-m|\le\sqrt{27/2}\delta+12\delta^2$. Under conditional centering the linear term averages to zero. Multiply by $4|c_\nu|<4(0.007676)$ and use the first row to obtain the stated constants. The error of the rounded rule uses the same calculation. See [the exact checks](verification.txt).

## 4. Proof of Theorem C

Use the edge flows from [issue 642](https://github.com/DTitovAI/physics-commons-research/blob/3cacb1b0a6171019ff57e3f63bd496949fb22437/pc-714-shell-minimax/edge.md), with $0<a<3$, $b'=3-a$. In coordinates $(x,y,z)$ the initial field is
$$
 (\sqrt a\cos z,\ \operatorname{Re}[e^{ix}(\sqrt{b'}+2i\sigma\delta\cos z)],\ 0),\qquad \sigma=\pm1 .
$$
Randomize the translation and the three cyclic orientations. The additional wave has norm $\delta$. It is supported at $(\pm1,0,\pm1)$, so the added covariance is independent of the sign and $a$, and the resolved covariance is fixed. The scalar $m$ agrees at $a$ and $3-a$.

Let $\mathcal U_a(t)$ solve $\partial_t f=\nu\partial_{zz}f-i\sqrt a\,e^{-\nu t}\cos z\,f$ from time zero. Write $H_a(t),K_a(t)$ for the real spatial means of $\mathcal U_a(t)1,\mathcal U_a(t)(i\cos z)$, respectively. Reality follows by parity of the cosine return walks. With $\langle X\rangle_\nu=e^{-2\nu T}X(T)+2\nu\int_0^T e^{-2\nu t}X(t)\,dt$, direct substitution gives
$$
 F_\sigma(a)=G(a)-\sigma\delta\,L_a-\delta^2 J_a,\qquad
 L_a=\sqrt{3-a}\langle H_a K_a\rangle_\nu,\quad J_a=\langle K_a^2\rangle_\nu .
$$
$G$ denotes the no-tail transfer. The weight has mass one. In the earlier edge proof $a_*\in(0.63396599,0.63396601)$, $b_*=3-a_*$ and $G(a_*)-G(b_*)=2R_4$.

For completeness put $x_t=\sqrt a\,t$, $\mu=10^{-6}T$. The undamped alternating summands for $H$ in absolute value are $(x_t^2/4)^j/(j!)^2$; those for $K$ are $(x_t/2)^{2j+1}/[j!(j+1)!]$. Indeed each multiplication moves the vertical frequency by one, and the latter walk starts with an extra cosine. Heat damping decreases each absolute summand. The first $K$ term is at least $(1-2\mu)x_t/2$ by vertical heat and shear decay. For $x_t<0.39$,
$$
 H\ge1-x_t^2/4-\frac{x_t^4}{64(1-x_t^2/36)},\quad
 K\ge(1-2\mu)x_t/2-x_t^3/16-\frac{x_t^5}{384(1-x_t^2/48)} .
$$
Both are nonnegative in this range. Upper-bound $K$ by summing the same absolute terms with positive signs. Keeping just the terminal term for lower bounds gives
$$
 (L_{a_*}+L_{b_*})/2>0.147,\quad (J_{b_*}-J_{a_*})/2>0.012,
 \quad L_{3/2}>0.18
$$
as checked by [the rational program](verify.py). Use opposite signs, minus at $a_*$ and plus at $b_*$. Their half-gap proves the first bound. For the centered bound choose a fair sign on each side. Finally take $a=3/2$ on both sides and switch signs. The unfiltered single-position distributions agree since $x\mapsto-x$ takes one initial vector value to the other under uniform translations, keeping $\cos z$ unchanged. The resolved laws also agree. Their half-gap equals $\delta L_{3/2}$. This last example uses no unbounded peaks or infinite mixtures.

## 5. Isotropic version

After periodic extension, apply an independent Haar orthogonal matrix to the argument and velocity as in §7 of issue 642. The unit shell is an isolated radial band. Transfer per unit volume and both scalar observations are unchanged. Matched covariances and single-position tensors stay matched. Each pairwise lower bound and each explicit upper bound therefore also applies to this rotated class. For the equality of minimax risks in that class, take pairs agreeing **after** rotation and apply the same correction construction to their rotated tensors. The discrepancies are invariant tensors. Averaging the signed directional corrections over the orthogonal group preserves the tensor cancellation, since averaging leaves the desired discrepancy unchanged. The added pairs have equal rotated covariances. The construction can equivalently be performed by applying the spanning argument to the invariant discrepancy and then rotating each correcting mixture independently. This is an isotropic subclass with a discrete radial spectrum, without a spatial mixing assertion.
