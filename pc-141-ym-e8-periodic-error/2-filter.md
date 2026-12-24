# 2. A signed error certificate from periodic measurements

Keep the [same cut](1-levels.md). Fix any integer stride $1\le h\le M$, write $\tau=h/M$ and put
$$
 x_i=(1-p_i^\tau)/\tau,\qquad q_\tau(z)=(1-\tau z)^{1/\tau},\qquad
 \mu=\sum_i p_i\,\delta_{x_i},\quad \beta=\sum_i p_i b_i\,\delta_{x_i}.
$$
Here $\delta_x$ denotes a point mass. In particular $x_0$ is the smallest node, $p_0=q_\tau(x_0)$. The use of the weight of an **individual** eigenvector is important. Multiple vectors can give the same node. Write $E$ for averaging over $i$ with weights $p_i$ and $X(i)=x_i$.

## Data and normalization

At lengths $M+jh$, measure
$$
 R_j=\frac{Z_{M+jh}}{Z_M^{\,1+jh/M}},\qquad
 m^{[j]}=\frac{\operatorname{Tr}(S^{M+jh-r} A)}{Z_{M+jh}},\qquad
 U_j=R_j(m^{[j]}-m).
$$
Use the original $A$, including all its **original** calibration constants. Thus $R_j=E p_i^{j\tau}$ and $U_j=E[p_i^{j\tau} b_i]$. A multiplicative rescaling of each step cancels when $A$ is rescaled by the matching $r$ steps. An independently renormalized partition function at each length would invalidate this step. Binomial expansion gives
$$
 s_l=\int x^l\,d\mu=\tau^{-l}\sum_{j=0}^l(-1)^j {l\choose j} R_j,\qquad
 w_l=\int x^l\,d\beta=\tau^{-l}\sum_{j=0}^l(-1)^j {l\choose j} U_j . \tag{2}
$$
In particular $s_0=1,w_0=0$. Full-period strides use replica traces. A single-step stride uses only $M$ through $M+l$ and requires scaled differences. Its stability cost can be large.

## Certificate

Use real polynomials $H,P$ and a real number $z$ with
$$
 E H^2>0,\qquad E[(X-z)H^2]\le0,\quad 0\le z<1/\tau,\quad
 P(x)\ge1\ \ (0\le x\le z).
$$
Write $q=q_\tau(z)$, $V=E P^2$, $W=\int P\,d\beta$. These satisfy
$$
 q\le p_0\le V,\qquad
 \boxed{\quad |\delta-W/V|^2\le C\, (1/q-1/V) .\quad} \tag{3}
$$
Indeed $x_0\le z$ by the Rayleigh quotient. Thus $P(x_0)\ge1$, and $V\ge p_0$. The desired difference is the pairing of $b$ with $\mathbf 1_{\{i=0\}}/p_0-P/V$. The squared norm of this real vector is
$1/p_0-2P(x_0)/V+1/V$. Now use (1). Since $E b=0$, the squared norm bound can even be reduced by $(1-E P/V)^2$. The unadjusted form will suffice. All coefficients can be chosen using the unmarked data alone.

## A canonical degree n procedure

Compress multiplication by $X$ to polynomials of degree at most $n$ in $L^2(\mu)$, quotienting null polynomials. If the support is finite and exhausted, use its full function space. In the monomial basis the two forms have matrices $(s_{i+j+1})$ and $(s_{i+j})$ for $0\le i,j\le n$. Write the distinct eigenvalues of the compression as $z_0<\cdots<z_b$. Use
$$
 z=z_0,\qquad H=P=P_n=\prod_{j=1}^b\frac{z_j-X}{z_j-z_0}.
$$
The empty product is one. The compression is self-adjoint and the constant is cyclic, since powers through the dimension minus one applied to it give the corresponding monomials. Thus the eigenvalues are simple. By interpolation, $P_n$ as a vector is the orthogonal projection of the constant onto the lowest eigenspace. Consequently $E P_n=E P_n^2=V_n\le1$, and $E XP_n^2=z_0 V_n$. The product is at least one to the left of $z_0$, so (3) applies. The lowest eigenvalue lies below $1/\tau$ since the mean does. Only periods $M,M+h,\ldots,M+(2n+1)h$ and the single bound (1) are needed. Only the marked moments through $n$ are used. These are the usual Gauss nodes and first cardinal polynomial. The use here is to bracket the weight of one state and control the error of a signed original insertion by the same readings.

## Enclosures without exact eigenvalues

If absolute errors in the $R_j$ and $U_j$ are bounded by $\epsilon$, each moment in (2) has error at most $(2/\tau)^l\epsilon$. For rigorous use one may choose concrete approximate polynomials, round roots of the other factors to numbers strictly above a certified $z$, normalize the product to one at $z$, and check the two inequalities on $H$ with enclosures. The Rayleigh witness and the product may differ. Given $V\le V_+$, $|W-\widehat W|\le e$ and $C\le C_+$, for every fixed $c\ge0$ one has
$$
 |\delta-c\widehat W|\le c e+\sqrt{C_+(1/q-2c+c^2 V_+)} .
$$
Use the same squared norm proof with $cP$. Errors in raw partition functions must first be propagated into the ratios and errors in calibration into the marked measurements. Failure to certify a witness gives no conclusion.

[Ordered limits and sharpness](3-limits.md) · [Rate and controls](4-rate.md)
