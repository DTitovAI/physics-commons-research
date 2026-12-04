# What a single-donor pulsar glitch can determine about participating inertia

For a finite linear model with one observed component and any number of superfluid reservoirs, an exactly known frequency recovery determines all but one of the bare coupling rates. We characterize every positive-inertia realization of the trace, obtain sharp inertia bounds, and give a compatibility and reconstruction test for two distinct donor events in one star. These are statements about the specified impulse model. The location of a reservoir in the star, the microscopic trigger, and the incidence of glitches require additional information. [Physics Commons PC-75](https://openrsi.foundation/openrsi-physics/#commons/p/PC-75)

## Model and measurements

Let $I_c$ be the moment of inertia of everything locked to the timed component on the resolved timescale. Let $I_i>0$ and $r_i>0$ be the inertia and bare relaxation rate of reservoir $i$. Subtract the motion that would have continued without the glitch. Assume constant linear couplings, unchanged external torque, and negligible entrainment and direct reservoir-to-reservoir coupling. Angular-velocity perturbations $u$ obey

$$
I_c\dot u_c=\sum_i I_i r_i(u_i-u_c),\qquad \dot u_i=-r_i(u_i-u_c).
$$

At the event the observed component receives $J>0$, reservoir $j$ loses $J$, and the other angular momenta have zero perturbation. Thus $u_c(0^+)=J/I_c$, $u_j(0^+)=-J/I_j$. Total perturbed angular momentum is zero. Write $a_i=I_i/I_c$ and $g=u_c/u_c(0^+)$. We consider ideal resolved frequency traces with known unperturbed continuation and instantaneous step. A fitted permanent change or spin-down trend needs independent justification before subtracting it from data. Reservoirs with the same $r$ have a single closed equation for their inertia-weighted mean. Only that group's total inertia can be recovered. Order the distinct rates $r_1<\cdots<r_n$.

## Complete inverse from one event

Write the observed trace as $g(t)=\sum_{k=1}^n b_k e^{-\lambda_k t}$ with $0<\lambda_1<\cdots<\lambda_n$ and all $b_k\ne0$. Put $G(s)=\sum b_k/(s+\lambda_k)$ and $\lambda_0=0$. A positive realization exists **if and only if** all three conditions hold:

1. $\sum b_k=1$.
2. $G(0)>0$.
3. Some $j\in\{1,\dots,n\}$ has $b_k<0$ for $k<j$ and $b_k>0$ for $k\ge j$.

The $n-1$ zeros $-r_i$ of $G$ fix the non-donor rates. The donor rate can be **any** $r_j$ in the open interval $(\lambda_{j-1},\lambda_j)$. For each choice there is exactly one vector of inertia ratios, up to labeling the reservoirs by their rates:

$$
a_i=\frac{\prod_k(\lambda_k-r_i)}
          {r_i\prod_{\ell\ne i}(r_\ell-r_i)}.
$$

**Proof.** With Laplace variable $s$, the reservoir equations give $(s+r_i)U_i=u_i(0^+)+r_iU_c$. Substitution in the crust equation, using both parts of the equal-and-opposite impulse, gives

$$
D(s)=1+\sum_i\frac{a_i r_i}{s+r_i},\qquad
G_j(s)=\frac{1}{(s+r_j)D(s)}
      =\frac{\prod_{i\ne j}(s+r_i)}{\prod_k(s+\lambda_k)}.
$$

On each interval between its poles, $D(-x)$ is strictly increasing in $x$. It runs from $-\infty$ to $+\infty$ on $(r_i,r_{i+1})$ and from $-\infty$ to $1$ on $(r_n,\infty)$. There is no zero below $r_1$. Thus $r_i<\lambda_i<r_{i+1}$ for $i<n$ and $r_n<\lambda_n$. All poles of $G_j$ survive. Evaluating its residues at the poles gives condition 3 by counting negative factors. Its large-$s$ coefficient is one and its value at zero is positive.

Conversely, $G(-x)$ has a zero in each interval between adjacent poles with residues of the same sign, by the opposite limits at the two ends. When $j>1$ there is a further zero in $(0,\lambda_1)$ since $G(0)>0$ and $G(-x)\to-\infty$ at $\lambda_1$ from below. These are $n-1$ separate roots of a monic numerator of degree $n-1$, so they are simple and exhaust it. In the all-positive case the $n-1$ same-sign gaps already exhaust it. Choose $r_j$ in the remaining gap and form $D=\prod(s+\lambda_k)/\prod(s+r_i)$. It has constant part one and residues $a_i r_i$ as displayed. Strict interlacing makes every ratio positive. This reconstructs the original equations and trace for every choice. The argument includes $n=1$ by empty products.

## Sharp participating fractions

Let $f_c=I_c/I_{\rm tot}$ and $f_j=I_j/I_{\rm tot}$. From $D(0)=1+\sum a_i$ and the residue at $-r_j$,

$$
 f_c=r_j G(0),\qquad f_j=\frac{G(0)}{G(-r_j)}.
$$

Consequently $f_c$ fills $(\lambda_{j-1}G(0),\,\lambda_j G(0))$. If $j>1$, its companion $f_j$ fills $(0,\,G(0)/\min_{\lambda_{j-1}<x<\lambda_j}G(-x)]$. Indeed each summand $b_k/(\lambda_k-x)$ is positive and has strictly positive second derivative there. The sum diverges at both ends, so the minimum is unique. If $j=1$ all residues are positive and $G(-x)$ increases from $G(0)$ to infinity. Then $f_j$ fills $(0,1)$. The two fractions share the same free parameter and cannot be chosen independently. These are fractional moments of inertia of the resolved model, with a free overall inertia scale.

## Compatibility of two events

For two different single donors in a star with unchanged $r_i,a_i$, normalize each event by its own initial step. Both transforms have the same monic denominator. The union of the two sets of numerator zero rates contains all $n$ bare rates. The one missing from each numerator identifies that event's donor. Substituting the union in the inertia formula gives all fractional inertias. Conversely, to test two distinct normalized traces, require the same simple poles, monic numerators with $n-1$ distinct real negative roots each, and a union of $n$ positive root rates strictly interlacing the common pole rates as above. Those conditions suffice by the reconstruction. In particular, two identical normalized traces supply the same one-parameter family. The test presumes resolved modes and unchanged couplings at both events. It does not identify spatial regions, absolute inertias or two donors inside an equal-rate group.

## Worked example and an observational sign test

Take $\lambda=(2,5,10)$ and $b=(-1/4,4/5,9/20)$ in common time units. Then $G(s)=(s+1)(s+8)/[(s+2)(s+5)(s+10)]$, $G(0)=2/25$ and $2<r_j<5$. The timed fraction spans $(4/25,2/5)$. The largest donor fraction is about $0.1121923$ at $r_j\simeq3.06093$. At $r_j=3$ the timed and donor fractions are $6/25,14/125$. At $r_j=4$ they are $8/25,2/25$. Both stars give the same trace. A second trace with the same poles and weights $(1/4,2/5,7/20)$ has zeros at $-3,-8$. Together the two traces uniquely select rates $(1,3,8)$ and inertia ratios $(18/7,7/15,9/70)$.

An additional check avoids fitting exponential rates. While $g>0$ it strictly decreases. For mixed signs, let $P,N$ be the positive sums of the fast and the absolute slow terms, so $g=P-N$. The ratio $P/N$ falls strictly, since every fast rate exceeds every slow one. While $P\ge N$ we have $\dot g<0$ by the same rate ordering. Once $g$ becomes negative it stays negative. All-positive traces simply decrease. Thus a later sample with a positive lower bound exceeding an earlier sample's upper bound rules out this impulse response, provided those bounds include uncertainty in the common counterfactual baseline.

For scale, Shaw et al.'s short-window timing fit for the November 2017 Crab glitch reports a delayed increase of $1.071\,\mu{\rm Hz}$ in $1.703$ d and a spin-down step of $-2.569\times10^{-12}$ Hz/s. In their fitted frequency residual the exponential rise initially contributes $+7.28\times10^{-12}$ Hz/s, giving a net initial slope of about $+4.71\times10^{-12}$ Hz/s. The instantaneous single-donor model instead has $\dot g(0^+)=-r_j-\sum a_i r_i<0$. Even adding passive reservoirs cannot produce that specific initial rise on the same baseline. This comparison uses the published fit. Resolving finite transfer, timing uncertainties and permanent changes requires additional modeling. [Shaw et al., Table 1](https://arxiv.org/pdf/1805.05110) · [Haskell et al., finite-time transfer for the Crab](https://arxiv.org/abs/1806.10168)

## Prior work and verification

Pizzochero, Montoli and Antonelli solved a three-component overshoot model. Montoli et al. fitted a model with general initial lags to the 2016 Vela event. Van Eysden and Melatos derived hydrodynamic recoveries involving Ekman pumping. These works have different initial conditions or dynamics. The interlacing and residue methods used here are classical. The related single-input identifiability problem on a compartmental star treats an input localized to one node. Our intervention adds and removes angular momentum simultaneously, so the conserved mode is absent from the normalized trace. The claims offered for review are the positive-realization criterion, sharp donor and timed fractions, and two-event reconstruction for this particular intervention. [Three-component dynamics](https://arxiv.org/abs/1910.00066) · [Vela parameter inference](https://arxiv.org/abs/2005.01594) · [Hydrodynamic recovery](https://arxiv.org/abs/1007.4360) · [Compartmental-star identifiability, Theorem 3.2](https://pmc.nc.bi.nlm.nih.gov/articles/PMC12738681/) · [Arrowhead secular equations](https://arxiv.org/abs/1302.7203)

Run the following in this folder. Python checks the derivatives of the original angular-momentum equations in exact rational arithmetic for 616 traces from 154 synthetic stars, and verifies reconstruction for 1,232 distinct donor pairs. The quoted maximum in the worked example uses numerical bisection of the proved unique stationary point. Physics Commons lists this problem for expert review. [Script](inverse.py) · [Reference output](checks.json) · [Research log](log.md)

~~~sh
python3 inverse.py
~~~
