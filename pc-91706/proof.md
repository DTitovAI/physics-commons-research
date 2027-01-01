# The constant-order speed of a thin Euler ring and the impulse outside its core

Denis Titov · PC-91706 · partial result

## 1. Result

Use the hypotheses and units of [Xiaotian Li, #17966](https://github.com/OpenRSI-Foundation/physics-commons/issues/17966). The axisymmetric flow has no swirl, $d\mu=w\,dr\,dz\ge0$, $\int d\mu=\int r^2d\mu=1$. The smooth initial support is in the disk of radius $\epsilon$ about $(1,0)$ and $w(r,z,0)\le C\epsilon^{-2}$. Write $K$ for kinetic energy, $Z$ for the least axial median, $L=|\log\epsilon|$, $\eta=L^{-1/2}$. Put
$$
 V_K=\frac{2K+3/2}{4\pi},\quad
 P(t)=\int r^2 z\,d\mu_t,\quad
 B_h(t)=\int_{|(r-1,z-Z(t))|>h} r^2\,d\mu_t.
$$
For each fixed $c>0$ the following estimates hold uniformly for $t>0$ as $\epsilon\to0$:
$$
 \begin{aligned}
 P(t)-P(0)&=V_K t+O(t/\sqrt L+\eta),\\
 Z(t)-Z(0)&=V_K t+\frac{L}{4\pi}\int_0^t B_{c\eta}(u)\,du
                   +O_c(t/\sqrt L+\eta).
 \end{aligned}                                                     \tag{1}
$$
In particular the impulse centroid has the universal correction. For the median the correction beyond it has a sign. Neither formula assumes a limiting velocity.

Here is a bound in terms of the initial profile. In area coordinates let
$$
 y=((r^2-1)/2,z)/\epsilon,\qquad f(y)=\epsilon^2 w(r,z,0)/r,
 \qquad I(g)=\iint \log(1/|y-y'|)g(y)g(y')\,dy\,dy'.
$$
Extend by zero and let $f^*$ be the radial nonincreasing rearrangement in the plane. Then
$$
 L B_{c\eta}(u)\le 2\{I(f^*)-I(f)\}+O_c(\log L/L)
 \quad\text{at all times}.                                      \tag{2}
$$
Thus the answer is yes for every energy-matched pair with both rearrangement deficits tending to zero. This includes time-dependent solutions launched from radially decreasing data in the displayed coordinates. For general pairs the double limsup in the question is at most the limsup of the **larger** deficit divided by $2\pi$.

Moreover an affirmative answer for **all** pairs is equivalent to
$$
 \limsup_{\epsilon\downarrow0}\limsup_{t\to\infty}
 \frac{L}{t}\int_0^t B_\eta(u)\,du=0                             \tag{3}
$$
for **each single family**. One may test with any fixed multiple of $\eta$. To prove necessity we construct an exactly energy-matched comparator for an arbitrary family. I do not know whether (3) always holds. An upper bound of order $1/L$ on the exterior impulse by itself does not settle (3).

### Comparison with the related submission

[Qingyun Qian, #18684](https://github.com/OpenRSI-Foundation/physics-commons/issues/18684) uses the same mixed weight $(3+r^2)/4$ globally and obtains the same constant $V_K$ for the median under extra hypotheses. Specifically, [the pinned derivation](https://github.com/QingyunQian/OpenProblemHunter/blob/e804bf494e7805475d0df795b5d99aaa188cfbe8/problems/fluid-dynamics/PC-091706-mixed-centroid-virial/submission/solution.md) assumes confinement to a fixed radial annulus and uniform circulation leakage $o(1/L)$ from a ball of radius $o(1/L)$. Those hypotheses imply (3) directly by the two moment constraints. I make no novelty claim for the mixed weight, angular cancellation or the value of the constant.

Here (1) retains the leading **signed correction** when leakage is only $O(1/L)$ and needs no uniform annular confinement. The impulse moment in (1) is $P_2$ alone in Qian's notation. Sections 4 and 5 give an initial-data estimate and the converse reduction using exact energy matching.

## 2. Kernel and available concentration

I use [Guo, Jeong and Zhao, §§1,2,4](https://arxiv.org/abs/2602.20131), abbreviated GJZ, especially (1.4), (2.1), Lemma 2.1 and Theorem 2.4. Their Problem 1 asks about the order-one correction. For context see also [Abe and Woo](https://arxiv.org/abs/2611.32919) on steady rings. The argument below involves the evolving flow. For the uniform unit disk $I=1/4$ by averaging $-\log\max(r,r')$ over the two radii. This gives $4\pi V_K=L+\log 8-1/4+o(1)$ as a normalization check, separate from the smooth-data theorem.

For $x=(r,z)$, $d=|x-x'|$, $s=d/\sqrt{rr'}$ and $D=s^2+2-2\cos\theta$ write
$$
 F=\int_0^\pi\frac{\cos\theta}{\sqrt D}\,d\theta,\quad
 F_1=\int_0^\pi\frac{\cos\theta}{D^{3/2}}\,d\theta,\quad
 F_2=\int_0^\pi\frac{1-\cos\theta}{D^{3/2}}\,d\theta .
$$
Here $F$ means GJZ's $F(s^2)$. With $\Delta r=r-r'$ and similarly for $z$,
$$
 2K=\iint\sqrt{rr'}F\,d\mu d\mu',\quad
 2\pi u(x)=\int\left[\frac{F_1}{r\sqrt{rr'}}(\Delta z,-\Delta r)
             +\frac{\sqrt{rr'}}{r^2}F_2(0,1)\right]\,d\mu'.
$$
Indeed $K=(8\pi)^{-1}\iint\omega(x_3)\cdot\omega(y_3)/|x_3-y_3|\,dx_3dy_3$ in three-dimensional variables. The azimuthal integrations supply $4\pi$, so GJZ energy is $K/\pi$.

Integration of $(\sin\theta/\sqrt D)'$ gives
$2F_2=F+s^2F_1$. Indeed the numerator of $2F_2-F-s^2F_1$ over $D^{3/2}$ is $-2(\cos\theta\,D-\sin^2\theta)$. We use $|s^2F_1|\le C$, $|F|\le C+\log_+(1/s)$, and at small $s$
$$
 F=\log(1/s)+c_0+O(s^2|\log s|),\qquad
 s^2F_1=1+O(s^2|\log s|),\qquad c_0=\log 8-2 .
$$
Here $\log_+ v=\max(\log v,0)$. The function $f$ is bounded, has mass one and support in a disk of radius $1+O(\epsilon)$. Initially $d/\epsilon$ agrees with the distance in $y$ up to relative $O(\epsilon)$ and $\sqrt{rr'}=1+O(\epsilon)$. Hence
$$
 2K=L+c_0+I(f)+O(\epsilon L)=L+O(1).                          \tag{4}
$$
The transported scalar $w/r$ stays bounded by $C'\epsilon^{-2}$ and is equimeasurable in measure $r\,dr\,dz$. Thus the time-dependent analogue $f_t$ of $f$ is equimeasurable with $f$. Smooth transport preserves compact support on finite time intervals. GJZ Assumption 2.2 now holds and their (2.4) yields a disk $C_t$ of radius $\sqrt\epsilon$ centred at $(r_*,z_*)$ with
$$
 |r_*-1|\le C/L,\qquad
 \int_{H\setminus C_t}(1+r^2)\,d\mu\le C/L,\qquad |Z-z_*|\le\sqrt\epsilon.   \tag{5}
$$
No differentiable choice of this disk is required.

We record two useful estimates. In integrals with factor $\sqrt{rr'}$, a bounded integrand over pairs with at least one point outside $C_t$ costs $O(1/L)$. Replacing the bounded integrand by $|F|$ costs $O(1)$ there and $O(1/L)$ if **both** points are outside. Indeed
$$
 |F|\le C+L+\log_+\sqrt{rr'}+\log_+(\epsilon/d).
$$
The third term after multiplication by $\sqrt{rr'}$ is bounded by $C(1+r^2)(1+r'^2)$. For the last one integrate first over $x'$ with $d<\epsilon$ using $w'\le C\epsilon^{-2}r'$ and $\int_{d<\epsilon}\log(\epsilon/d)\,dx'=O(\epsilon^2)$. This costs at most $C(1+r^2)$ at $x$, which may be taken to be the outside point. The same last-term argument works for any fixed multiple of $\epsilon$. On pairs from $C_t$ to distance at least $c\eta$ from its centre the $F$ integral is $O_c(\log L/L)$ by the distance bound and (5).

## 3. Two test functions and the disk-independent drift

Let $\chi$ be smooth even, equal to 1 on $[-1,1]$, zero outside $[-2,2]$, and between 0 and 1. Let $\psi(s)=\int_0^s\chi(v)\,dv$. With $h$ any fixed positive multiple of $\eta$ define
$$
 G(r)=\frac{3+r^2}{4},\quad
 T_a=\chi((r-1)/h)\,h\psi((z-a)/h),\quad
 \theta_a=\chi((r-1)/h)\chi((z-a)/h),\quad \Phi_a=G T_a .
$$
The reason for the choice of $G$ is $G'/r=1/2$ and $(G/r)'(1)=-1/2$.

Choose $a=a_h(t)$ by $\int\Phi_a\,d\mu=0$. At $a=z_*$ the integral is $O(\sqrt\epsilon+h/L)$ by (5). Throughout $|a-z_*|\le h/2$ the negative of the derivative is $D_a=\int G\theta_a\,d\mu$ is $1+O(1/L)$, and globally the integral is nonincreasing. Thus the root is unique, differentiable by smooth transport, and
$|a-Z|=O(\sqrt\epsilon+h/L)$.
Set $\beta=G(r_*)/r_*^2=1+O(1/L)$ and $b_h=\int r^2(1-\theta_a)\,d\mu$. Then
$$
 0\le b_h=O(1/L),\qquad D_a=\beta(1-b_h)+O(\sqrt\epsilon+h/L).    \tag{6}
$$
In fact $G-\beta r^2=O(\sqrt\epsilon)$ on $C_t$ and $O(h)$ on the rest of the support of $\theta_a$.

We use a second function $\Psi_a=r^2(z-a)+(G-r^2)T_a$. For either $U=\Phi_a,\Psi_a$ put $\mathcal N(U)=\int u\cdot\nabla U\,d\mu$ with $a$ held fixed. We claim
$$
 4\pi\mathcal N(U)=\beta\,2K+3/2+O_c(L^{-1/2}).                   \tag{7}
$$
Here and below constants may depend on the fixed ratio $h/\eta$. For the $F_1$ term, symmetrize. With $A_U=U_r/r$, $B_U=U_z/r$, its contribution to the left side of (7) is
$$
 \iint \frac{F_1}{\sqrt{rr'}}
 \left[(A_U-A_U')\Delta z-(B_U-B_U')\Delta r\right]\,d\mu d\mu'.
$$
Both coefficients are globally Lipschitz with constant $O(1/h)$. The cutoff part lies away from the axis and $\psi$ is bounded. For $r^2(z-a)$ the coefficients are $2(z-a),r$. Thus all pairs outside $C_t\times C_t$ cost $O(1/(hL))$ using $d^2=rr's^2$. On the disk both functions equal $G(r)(z-a)$, so the square bracket equals
$\tfrac12 d^2+O(d^2/L)$, in every direction. The contribution is $1/2+O(1/L)$.

For the other term use the exact kernel identity to get
$$
 \iint \sqrt{rr'}\,\frac{U_z(x)}{r^2}(F+s^2F_1)\,d\mu d\mu'.
$$
The coefficient is bounded and equals $\beta+O(\sqrt\epsilon)$ on the disk. The part with $s^2F_1$ is $1+O(1/L)$. For $F$, replace the coefficient by $\beta$. The error for $x\in C_t$ is $O(\sqrt\epsilon L)$. For $x$ outside the disk but within $h/2$ of its centre the coefficient error is $O(h)$ and the integrated kernel costs $O(1)$. Farther out, use the two outside-point and separated-pair estimates at the end of §2. This proves (7).

Transport and (6) now give
$$
 4\pi a'=4\pi\mathcal N(\Phi_a)/D_a=2K+3/2+L b_h+O_c(L^{-1/2}).  \tag{8}
$$
In particular $4\pi a'=2K+O(1)$. The bounded multiplier lies between two disk tests:
$B_{4h}\le b_h\le B_{h/2}$ by the estimate for $|a-Z|$. To obtain (1) for the hard cutoff $c\eta$, integrate (8) first with $h=c\eta/4$ for the upper bound on the integral of $B_{c\eta}$ and then with $h=2c\eta$ for the lower bound. The two centres have uniformly small endpoint differences. The least median is measurable, for instance by testing the distribution function at rational levels.

For the impulse centroid use
$$
 \widetilde P=a+\int\Psi_a\,d\mu
              = P+\int(G-r^2)T_a\,d\mu .
$$
The correction is $O(h^2)$. Here $\int(-\partial_a\Psi_a)\,d\mu=1+\int(G-r^2)\theta_a\,d\mu=\beta+O(\sqrt\epsilon+h/L)$ by the same subtraction as (6), since $(\beta-1)b_h=O(L^{-2})$. Thus
$4\pi\widetilde P'=4\pi\mathcal N(\Psi_a)+(1-\beta+O(\sqrt\epsilon+h/L))4\pi a'=2K+3/2+O_c(L^{-1/2})$.
Integration proves the first line of (1).

## 4. A bound on the impulse loss from initial data

Set $A=\int\sqrt r\,d\mu\le1$, and $D$ equal to the exterior of the disk of radius $c\eta$ about $(1,Z)$. Write $A_D=\int_D\sqrt r\,d\mu$. We have $1-A=O(1/L)$ by (5) and
$$
 1-A=\tfrac14\int(3+r^2-4\sqrt r)\,d\mu
$$
with nonnegative integrand by the tangent inequality for the fourth root at 1. Fix $R=8$, set $B=L-\log R+c_0$. I claim
$$
 2K\le BA^2-2L A_D+\log R+I(f^*)+O_c(\log L/L).                 \tag{9}
$$

Subtract the constant $B$ from $F$ under the integral. On the two ordered products of $C_t$ with $D$ the remaining integral is $-2L A_D+O_c(\log L/L)$ by separation, (5), and $\int_{C_t}\sqrt r\,d\mu=1+O(1/L)$. On all other pairs outside the disk product $C_t\times C_t$ the **upper** bound on the remainder is $O(1/L)$ after integration. Indeed the $L$ term in the bound of §2 has been subtracted and all remaining positive terms integrate to $O(1/L)$ there.

On the disk product use the small-$s$ expansion:
$$
 F-B\le \log_+(R\epsilon/d)+O(1/L).
$$
Changing to $y$ at time $t$ replaces the logarithm by $\log_+(R/|y-y'|)$ up to $O(1/L)$ by the exact radial difference factor $(r+r')/2$. The prefactor $\sqrt{rr'}=1+O(1/L)$ costs the same after integration by the logarithmic bound. Extend the nonnegative integral to the whole plane. The Riesz rearrangement inequality applied to this integrable radial decreasing kernel and $f_t$ bounds it by the integral with $f^*$, since $f_t^*=f^*$. The support of $f^*$ has diameter less than $R$ by the initial support bound. The resulting value is $\log R+I(f^*)$, proving (9).

Subtract (4), using $1-A^2=2(1-A)+O(L^{-2})$. We get
$$
 I(f^*)-I(f)+O_c(\log L/L)
 \ \ge\ 2L(1-A+A_D)
 \ \ge\ \frac L2\int_D(3+r^2)\,d\mu .
$$
In particular (2) holds. The difference of two nonnegative tail terms is bounded in absolute value by the larger one, yielding the stated pair bound.

## 5. Exact comparator and logical scope

Sufficiency of (3) follows from (1). For necessity start with any one family. Fix a smooth planar radial nonincreasing probability density $g$ supported in the unit disk. For $a$ in a fixed compact subinterval of $(0,\infty)$ take
$$
 w^a(r,z)=\frac{r}{(a\epsilon)^2}\,
 g\!\left(\frac{r^2-1}{2a\epsilon},\frac z{a\epsilon}\right).
$$
Both moments are exactly one by change of variables and zero first radial-coordinate mean. Its energy is continuous in $a$ by the integrable logarithmic singularity in fixed coordinates, and
$2K^a=L+c_0+I(g)-\log a+O(\epsilon L)$ uniformly on this interval. Since $I(f)$ stays bounded, choose two fixed positive scales straddling the desired energy for every sufficiently small $\epsilon$. By continuity there exists $a_\epsilon$ between them with $K^{a_\epsilon}=K$ exactly.

Both initial supports fit a disk of radius $\epsilon'=C_1\epsilon$ with a fixed $C_1$, and both amplitude bounds hold with a fixed enlarged constant in that parameter. Relabel both families by $\epsilon'$ when invoking the universal question. The comparator has zero deficit in (2) in either scaling. Its speed thus agrees with $V_K$ up to a vanishing error in the prescribed order of limits. Apply the universal assertion to this pair and use (1) for the original family in its original parameter. This gives (3). The squeeze in §3 works for every fixed $c$.

This reduction leaves a dynamical question. Rearrangement preserves all level volumes but can strictly increase logarithmic interaction. For general initial profiles a fixed positive deficit in (2) still permits an order-one speed correction. Neither a trajectory with that correction nor its exclusion follows from this bound.
