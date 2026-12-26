# How long and how accurate must periodic traces be to resolve a transfer gap?

Denis Titov · Independent researcher · PC-141 · [YM-E1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) · Partial result

## 1. Statement

Use a positive semidefinite trace-class transfer $S$ with simple top $\lambda>0$, second eigenvalue $\lambda_1$ counted with multiplicity and $m=-\log(\lambda_1/\lambda)$, with infinity allowed for rank one. The available readings are $Z(j)=\operatorname{Tr} S^j$, in a common normalization, with individual deterministic relative errors at most $\eta$. Assume
$$
                     \operatorname{Tr}(S/\lambda)\le e^B .
$$
The scale $\lambda$ is unknown. The main tradeoff below concerns resolving $\min(m,1/q)$ in lattice units (or equivalently the physical gap capped at $1/(qa)$ for spacing $a$). The same construction gives an uncapped result using a prior upper bound on $m$.

**Theorem 1.** For integer stride $q\ge1$, cap parameter $K>0$, and desired lattice width $\delta>0$, set
$$
 \tau=q\delta/3,\quad H=2B+K,\quad
 d=\left\lceil{H+\log16\over4\sqrt{\tau}}\right\rceil,\quad n=2d+1.
$$
The readings at periods $qj,2qj$ for $1\le j\le n$ suffice for an interval of width at most $\delta$ for $\min(m,K/q)$ if
$$
               \eta\ \le\ \eta_*={1\over8}\,6^{-2d}\exp[-n(K+\tau)]. \tag{1}
$$
In particular only even periods are required with even $q$. No assumptions about the number, multiplicity or spacing of the excited levels enter.

**Theorem 2.** Let $B\ge4$, $0<\delta\le1/64$. Write
$$
 \ell=\left\lfloor{B\over 2\sqrt{28\delta}}\right\rfloor,\qquad
 \log(20\ell^3)\le B/2 .                                           \tag{2}
$$
Suppose the period budget $L$ is in the range
$$
       16 B/\sqrt\delta\le L\le
       \min\{B/\delta,\ \ell^2/[2(B+\log2)]\}.                       \tag{3}
$$
The range is intended for small $\delta$ and sufficiently large $B$, and can be empty outside that regime. Choose the largest even integer $q\le(L\sqrt\delta/(8B))^2$. For the capped problem with $K=1$ a log precision $\log(1/\eta)=192 B^2/(\delta L)$ suffices. Even allowing **all** periods through $L$, a guaranteed interval of width $\delta$ over the above transfer class requires
$$
           \log(1/\eta)>{\ell^2\over2L}\ \ge\ {B^2\over896\,\delta L}.   \tag{4}
$$
This lower bound already holds for strictly entrywise positive real symmetric stochastic positive definite matrices. For $L\le\ell$ the constructed pair agrees exactly, and no precision suffices for an interval of width $\delta$ when the cap is at least $5\delta$. The lower bound concerns the general spectral class, not the Wilson subclass. Logs are natural. The resource is relative precision on the traces themselves, without a model for the work of evaluating an integral.

## 2. An explicit estimator

Let $s=\lambda^q$. Use $U=S^q$ and its second exterior power $W$. Their tops are $s,w=s^2 e^{-qm}$. The moments are
$$
     u_j=Z(qj),\qquad w_j=(Z(qj)^2-Z(2qj))/2.
$$
Indeed $W$ has the pairwise products indexed by unordered distinct eigenvector indices, including repeated eigenvalues. Form $\widehat u_j,\widehat w_j$ by the same formulas from the measured readings. Since $u_j\le e^B s^j$ and $Z(2qj)\le u_j^2$, for $\eta\le1$,
$$
 |\widehat u_j-u_j|\le\eta e^B s^j,\qquad
 |\widehat w_j-w_j|\le2\eta e^{2B}s^{2j}.                          \tag{5}
$$
This is an **absolute** allowance on the subtracted moments, which may be tiny.

Let $T_d(\cos x)=\cos(dx)$ and
$$
 f(x)=xT_d(2x-1)^2=\sum_{j=1}^n c_j x^j .
$$
All its roots are real and nonnegative, hence $\sum_j|c_j|=|f(-1)|=T_d(3)^2\le6^{2d}$. For each measured moment list $\widehat v$ take
$$
 R(\widehat v)=\sup\left\{z>0:\sum_{j=1}^n c_j\widehat v_j/z^j>2e^H\right\},
 \qquad \sup\varnothing=0.                                        \tag{6}
$$
The score need not be monotone. Use the last strict crossing, ignoring isolated tangencies from below. This is a finite polynomial sign problem after multiplying by $z^n$. In particular it permits exact root isolation with rational readings and a rational threshold strictly between $3e^H/2$ and $3e^H$. Only the two bounds below on this threshold matter. Use outward rounding for reported log endpoints and allow extra width for such rounding (or start with a smaller $\delta$).

Put $\hat s=R(\widehat u)$ and $\hat w=R(\widehat w)$. Then
$$
 s e^{-\tau}\le\hat s\le s,\qquad \hat w\le s^2 e^{-\min(qm,K)},\qquad
 \hat w\ge w e^{-\tau}\quad\text{if }qm\le K.                     \tag{7}
$$
To prove the upper inequalities take $z\ge s$ for $U$ or $z\ge s^2e^{-\min(qm,K)}$ for $W$. Every true eigenvalue divided by $z$ lies in $[0,1]$, where $0\le f(x)\le x$. The exact score is at most $e^H$, since $\operatorname{Tr}W\le e^{2B}s^2/2$. For the lower inequalities test at $z=s e^{-\tau}$ or $z=w e^{-\tau}$ in the indicated case. All contributions are nonnegative and the top alone gives
$$
 f(e^\tau)\ge\tfrac14\exp(4d\sqrt\tau)\ge4e^H.
$$
Here $\operatorname{arcosh}(2e^\tau-1)=2\operatorname{arcosh}(e^{\tau/2})\ge2\sqrt\tau$ since $\cosh x\le e^{x^2/2}$. At **all** points used, (5) and $s^2/z\le e^{K+\tau}$ in the exterior test, or $s/z\le e^\tau$ in the first, bound the score error by $2\eta e^{2B}6^{2d}e^{n(K+\tau)}\le e^H/4$. This proves (7). No control on smaller trial thresholds is needed.

Compute $h=\min(K,2\log\hat s-\log\hat w)$, using $h=K$ if $\hat w=0$. By (7),
$$
              \min(m,K/q)\in
        [(h-\tau)/q,\ (h+2\tau)/q]\cap[0,K/q].                     \tag{8}
$$
Indeed for $qm\le K$ the error in the log ratio lies in $[-2\tau,\tau]$ before upper clipping. For $qm>K$ only the lower estimate $h\ge K-2\tau$ is needed. This proves Theorem 1.

For (3) we have $q\delta\le1/64$ and $q\ge (L\sqrt\delta/(8B))^2/2$. From $B\ge4$ and $K=1$,
$$
 d\le 1+{3\sqrt3\,B\over4\sqrt{q\delta}},\qquad
 2qn\le8B\sqrt{q/\delta}\le L,\qquad
 \log(1/\eta_*)\le 16B/\sqrt{q\delta}\le192 B^2/(\delta L).
$$
The middle and last estimates follow by substitution using $\sqrt{q\delta}\le1$, $\log6<1.8$ and $\tau\le1/3$. This proves the sufficient part.

## 3. An obstruction even with all intermediate periods

Here we use the exact pair of [#9815, §4](https://github.com/DTitovAI/physics-commons-research/blob/7891eec979a0cfe8970d1b19baf6a55d798b8174/pc-141-ym-e3-local-transfer/proof.md) and extend its obstruction to noisy longer times. For completeness the construction is included.

Let $l=\ell\ge2$, $v=l\sqrt{28\delta}\le l$, $x_*=\cosh(v/l)$, and $J=\lceil16 l^2 e^v\rceil$. Use $J$ copies of each $\cos\theta_i$, $\theta_i=(i-1/2)\pi/l$, $1\le i\le l$, and an extra point 1. For a second list replace 1 by $x_*$ and change the angles to $\theta_i+r_i$. Equality of Chebyshev sums for orders $j=1,\ldots,l$ requires
$$
 \sum_i\sin(j\theta_i)r_i={\cosh(jv/l)-1\over jJ}+
 \sum_i{\cos(j(\theta_i+r_i))-\cos(j\theta_i)+j r_i\sin(j\theta_i)\over j}.
$$
By the product-to-sum identity, summing cosine progressions on this grid gives orthogonal sine rows with squared norms $l/2$ for $j<l$ and $l$ for $j=l$. The inverse has maximum row sum in absolute value at most 2. In the sup ball of radius $1/(4l^2)$ the nonlinear term has Lipschitz constant at most $1/4$ since each derivative has magnitude at most $j/(4l^2)$. After applying the inverse the map contracts by at most $1/2$ and its value at zero has norm at most $2e^v/J\le1/(8l^2)$. This proves existence by contraction. Equal sums now hold for all polynomials through degree $l$.

Apply $x\mapsto(2+x)/[(2+x_*)e^\delta]$ to both lists and add a common top 1. The two lattice gaps are
$$
       \delta,\qquad \delta+\log((2+x_*)/3)\ \ge\ 5\delta .
$$
Indeed $\cosh z\ge 1+z^2/2$ and $\log(1+z^2/6)\ge z^2/7$ for $0\le z\le1$. The cap in (3) exceeds $5\delta$. The common dimension $D=lJ+2\le20 l^3 e^v\le e^B$ bounds the normalized trace. For either sorted list $1=\mu_1>\mu_2\ge\cdots\ge\mu_D>0$ put $\mu_{D+1}=0$. Let $P_j$ average within the cells of nested partitions of $D$ points into $j$ cells, splitting one cell each time. Then $\sum_{j=1}^D(\mu_j-\mu_{j+1})P_j$ is stochastic with strictly positive entries by the first term. The projection increments have rank one and yield exactly the listed spectrum. This proves the exact part.

For any integer $j\ge1$ approximate $x^j$ on $[0,1]$ by degree $l$. Write $x=(1+\cos t)/2$. Expanding $\cos^{2j}(t/2)$ in exponentials and retaining frequencies $|i|\le l$ gives such a polynomial by cosine symmetry, with uniform error at most
$$
 \Pr(|\mathrm{Bin}(2j,1/2)-j|>l)\le 2e^{-l^2/j}.
$$
For example use the centered moment generating function $\cosh(u/2)^{2j}\le e^{ju^2/4}$ with $u=2l/j$ on both tails. The traces of the two lists therefore differ by at most $4D e^{-l^2/L}$ for every $j\le L$. Both traces are at least one. Their midpoint at **each** period is compatible with either matrix at relative tolerance $2D e^{-l^2/L}$. Under (3) this is at most $e^{-l^2/(2L)}$. No sequence of adaptive choices among those periods can distinguish the two from these readings. This proves (4), using $l\ge B/(4\sqrt{28\delta})$. The argument allows arbitrary deterministic errors in the prescribed intervals. It does not require a probabilistic noise model.

## 4. Application to four-dimensional Wilson tori

Use probability Haar measure, a periodic spatial three-torus of $V$ sites with sides at least two, and the defining $SU(2)$ weight $\exp[-b(1-\operatorname{ReTr}U_p/2)]$, $b>0$. Use the usual positive physical time transfer with gauge projection and half spatial weights on the two time faces. The Wilson trace representation gives the periodic partition sums above. Keep the same coupling, spatial section, mesh and normalization per step throughout. For background see the [E1 roadmap](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) and the [earlier transfer setup](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770).

Even the crude $B=12bV$ suffices for the capped construction: the one-step kernel, including the average over temporal links, lies between $e^{-12bV}$ and one. Indeed the spatial and temporal weights together have the equivalent of $6V$ plaquettes, each action between zero and two. The constant function gives the lower bound on $\lambda$ and the diagonal integral bounds the trace by one. The kernel is continuous, strictly positive in configuration space, with simple positive leading vector. For operator positivity the temporal convolution kernel is positive semidefinite since $\exp(b\,\operatorname{ReTr}(UV^*)/2)$ is an exponential of a real inner product, hence a positive sum of tensor power kernels. Multiplication by the half weights and gauge projection preserve this property. The trace formula for a continuous positive kernel on the compact configuration space follows by integrating its diagonal, or by the positive feature expansion and monotone convergence of the sum of squared features. The projection kills the complementary gauge modes, so the full and physical nonzero spectra agree.

For an uncapped reading one may import the previously derived bounds
$$
 B=64V+\tfrac32\log(1+b)+\log\log(e+b),\qquad
 m\le M_0=13000+4\max(0,\log(1/b))
$$
from [#6454, Eq. (4)](https://github.com/DTitovAI/physics-commons-research/blob/1966efbd4fca0e095c292da37962be9c260d9578/pc-141-ym-e1-thermal-resolution/2-trace.md) and [Eq. (8)](https://github.com/DTitovAI/physics-commons-research/blob/1966efbd4fca0e095c292da37962be9c260d9578/pc-141-ym-e1-thermal-resolution/3-local.md). Any sharper verified inputs work in their place. In particular [Sun, #7281, Theorems 1–2](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/338f8c07449832965497a5d57fa96493dde9ba12/ym-e1/proof.md) reports 18 and 790 in place of 64 and 13000. The elementary capped route above is independent of those improvements.

Set $q=2$, $\delta=a\epsilon$, and $K=2M_0$ for the full gap. Equations (1) and (8) give a physical interval of width $\epsilon$ at maximal period
$$
 4(2\lceil(2B+2M_0+\log16)/(4\sqrt{2a\epsilon/3})\rceil+1).
$$
This trades the two lengths of [#6454, Eq. (9)](https://github.com/DTitovAI/physics-commons-research/blob/1966efbd4fca0e095c292da37962be9c260d9578/pc-141-ym-e1-thermal-resolution/4-block.md) and [#7281, Eq. (3.3)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7281) for a list of lengths. For fixed $B,M_0$ the dependence on $a\epsilon$ changes from the inverse first power to the inverse square root. The number of readings increases. There is no claim of cheaper overall integration.

For the E1 lower-limit question it suffices to set $K=1,q=2$, irrespective of $M_0$. Write $r_{Nk}$ for the left endpoint of (8) divided by $a_N$ at $\epsilon=\epsilon_*/k$ for a fixed physical $\epsilon_*>0$. Then
$$
      \liminf_k\liminf_N r_{Nk}
         =\liminf_k\liminf_N m_{Nk}/a_N .                          \tag{9}
$$
Indeed the capped physical value lies between $r_{Nk}$ and $r_{Nk}+\epsilon_*/k$, and its cap $1/(2a_N)$ diverges in the inner limit for each fixed $k$. The same proof applies to varying strides if $q a_N\to0$ there. No exchange of limits is needed. This construction gives computable inequalities to test. It gives no positive lower bound on the left of (9) along the selected family. The temporal extents may still diverge in physical units.

## 5. Scope of the advance

Polynomial edge detection from power sums and exact moment ambiguity have a long history. See [Anari, Oveis Gharan, Saberi and Srivastava](https://arxiv.org/abs/1704.03892) on finite largest roots and [Wagman](https://arxiv.org/abs/2406.20009) on transfer-matrix Lanczos methods. The exterior-square estimator and the exact matching pair in [#9815, §§2 and 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/9815) already address exact data in a three-dimensional application. Here the additional result is the two-sided dependence on the longest available period **and raw relative precision** in (3), with a scale-free estimator, explicit subtraction error and a capped variant that removes the one-step excitation input for the physical lower limit. Neither exact moment ambiguity nor spectral lower bounds for arbitrary positive matrices imply a Wilson-specific impossibility. Further physical input could evade the precision obstruction. YM-E1 and PC-141 remain open.
