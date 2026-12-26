# A fourth unbiased vector is impossible for the quadratic-residue triples in dimensions 3 mod 4 above three

**Theorem (PC-11815).** For every prime $p\ge7$ with $p\equiv3\pmod4$, the three bases in [the question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11815) have no common unbiased unit vector. This gives strong unextendibility and in particular rules out a fourth basis. The conjecture about a fourth basis appears after Lemma 2 of [Grassl, McNulty, Mišta and Paterek, §III](https://arxiv.org/abs/1611.08962), which reports the cases 7 and 11.

## Convert the three measurements to phase equations

Use $\zeta=\exp(2\pi i/p)$, $\chi$ the quadratic character with $\chi(0)=0$, $\delta$ the indicator of zero, and $\tau=i\sqrt p$. The unnormalized seed in the question is
$$
 c_j=\frac{1+\tau(\chi(j)+\delta(j))}{1-\tau}.
$$
Put $U_\pm x(k)=\sum_j\zeta^{\pm kj}x(j)$. The Fourier coefficients $U_+c(k)$ have value $\tau$ at zero and $\tau(1+\chi(k)G)/(1-\tau)$ elsewhere, where $G=\sum_j\chi(j)\zeta^j$. Indeed $p=-\tau^2$. We only need $G=\pm\tau$, which follows from $\overline G=-G$ in the complex numbers and $|G|^2=p$ by Parseval and the character sum at nonzero frequencies. Thus the seed in normalized Fourier coordinates is $1/\sqrt p$ times a phase vector proportional to
$$
 D_j=1+\tau(\epsilon\chi(j)-\delta(j)),\qquad \epsilon=G/\tau=\pm1.
$$
All $D_j$ have the same modulus. Cyclic shifts just multiply these coordinates by Fourier characters.

Use these Fourier coordinates for a hypothetical vector. The coordinate and Fourier bases become the Fourier and coordinate bases up to relabeling. Consequently the vector has phase entries divided by $\sqrt p$ and the unnormalized Fourier sum of its phases has modulus $\sqrt p$ at every frequency. The same must hold after dividing the phases by the phase vector of the seed. Conjugate the phases, and normalize the zeroth phase to 1, calling the result $x$. Conjugation reverses Fourier frequencies. Hence for $y_j=1/x_j$ the two pointwise products
$$
 (U_+x)(U_-y)=p,\qquad
 (U_+(Dx))(U_-(D^{-1}y))=p
$$
must hold. The constant removed from $D$ cancels between the reciprocal factors. This derivation uses all shifts of the given seed, without imposing any symmetry on $x$.

## Weighted interpolation lemma

**Credit.** The scaled interpolation, Fourier reversal and integrality argument below already occur in [Yu and Qian, proof for PC-11817, §1.1](https://github.com/hmyuuu/OP/blob/ece0b923af60d4e549d4e59c96146a5e656d3033/problems/PC-011817-weyl-heisenberg-unextendibility/proof.md) from [submission #3427](https://github.com/OpenRSI-Foundation/physics-commons/issues/3427). Their application is to the global Weyl–Heisenberg construction in composite dimension. We give the calculation here in our notation. Our application uses the reduced multiplier of the prescribed triple in prime dimension and the resulting separable quadratic.

Write $m=p-1$.
We need only algebraic equalities. Suppose $x(0)=1$, $y(j)x(j)=1$ and
$$
 (U_+x)(k)(U_-y)(k)=p
$$
for all $k$. Additional polynomial equations with algebraic coefficients may be imposed at the same time. If the system has a complex solution it has one over $\overline{\mathbb Q}$ by the weak Nullstellensatz (a proper ideal over the algebraically closed coefficient field). This uses no assumption that conjugation survives a change of field. The unknown $y$ is a separate reciprocal variable. Work in a finite extension of $\mathbb Q_p$ containing the images of all the entries and constants, adjoining $s$ with $s^2=\zeta-1$. Use valuation $v(s)=1$, valuation ring $\mathcal O$ and residue field $K$. The product formula for the cyclotomic polynomial at 1 gives
$$
 v(p)=2m,\qquad p/s^{2m}=\prod_{a=1}^{m}\frac{1-\zeta^a}{s^2},\qquad
 \overline{p/s^{2m}}=m!=-1.
$$
Indeed $\zeta$ reduces to 1, and each quotient reduces to $-a$. Throughout this section overbars indicate reduction.

Interpolate on the **scaled** grid $s j$, $0\le j\le m$, by a polynomial of degree at most $m$. These polynomials multiply as functions modulo $\prod_{j=0}^m(X-sj)$. The ones with integral coefficients form a ring whose reduction is
$R=K[X]/(X^p)$. The interpolation is first done over the field, not by dividing in the residue ring.

**Fourier map.** On this lattice $U_\pm/s^m$ is integral and reduces to
$$
 T_\pm(X^a)=-\frac{(\pm X)^{m-a}}{(m-a)!},\qquad 0\le a\le m.
$$
For the plus sign expand $(1+s^2)^{jk}$ through binomial index $m$. Higher terms vanish after reduction even after division by $s^m$ and interpolation in $s k$, which costs at most another $m$ units of valuation by the Lagrange formula. For the minus sign use the binomial series with exponent $-jk$, with the same tail estimate. On input $(sj)^a$ the degree-$l$ term of $\binom{\pm jk}{n}$ in $jk$, $l\le n\le m$, contributes a constant in $\mathcal O$ times
$$
 s^{2n-l+a-m} X^l \sum_{j=0}^{m} j^{a+l}.
$$
When $a+l<m$ the sum is divisible by $p$ (also for exponent zero). When $a+l>m$ the power of $s$ is positive. The only surviving terms have $a+l=m$ and $n=l$, giving the displayed rule since the sum reduces to $-1$.

**No loss of normalization.** Scale the interpolants of $x,y$ by field elements $\alpha,\beta$ respectively so that each has integral coefficients with at least one unit. Both scalars are integral since the original constant terms are 1. Write $F,P$ for the resulting nonzero reductions. If $\alpha\beta$ were a nonunit, the identities would give
$$
 FP=0,\qquad (T_+F)(T_-P)=0\quad\text{in }R .
$$
The first would force $\operatorname{ord}_0 F+\operatorname{ord}_0 P\ge p$. The second would force $(m-\deg F)+(m-\deg P)\ge p$, since both transforms reverse degrees with nonzero weights. These bounds are incompatible. Thus both scalars are units and we can take them equal to 1. We obtain
$$
 F(0)=P(0)=1,\qquad FP=1,\qquad (T_+F)(T_-P)=-1\quad\text{in }R. \tag{1}
$$
For any additional integral interpolated multiplier $D$ with invertible reduction $C$, its inverse is also integral (the multiplication matrix is invertible modulo the maximal ideal). If the unscaled Fourier product for $(Dx,D^{-1}y)$ is again $p$, then
$$
 T_+(CF)\,T_-(C^{-1}P)=-1. \tag{2}
$$
Neither equation assumes that a product of reduced representatives is an ordinary polynomial identity beyond degree $m$.

## A constant shift in both Fourier factors

Since $\tau^2=-p$, the reduction $e$ of $\tau/s^m$ has $e^2=1$. Interpolate the function $\epsilon\chi-\delta$ first on the unscaled grid $j$. Its coefficients are integral, since all the nodes have distinct residues. The reduced polynomial is $\epsilon X^{m/2}-1+X^m$ by Euler's criterion. On replacing $X$ by $X/s$ and multiplying by $\tau$, the only term surviving reduction is $eX^m$. This gives
$$
 C=1+eX^m,\qquad C^{-1}=1-eX^m.
$$
Set $A=T_+F$, $B=T_-P$. Since $F(0)=P(0)=1$, equations (1) and (2) become
$$
 AB=-1,\qquad (A-e)(B+e)=-1 .
$$
Thus $B=A-e$ and $A^2-eA+1=0$. Its discriminant $-3$ is nonzero in characteristic $p\ge7$. In the local ring $R$ a root must be constant. In detail, subtract the equation at $a=A(0)$ and factor to get $(A-a)(A+a-e)=0$. The second factor has nonzero constant coefficient $2a-e$ and is a unit.

But the coefficient of $X^m$ in $A$ is $-F(0)/m!=1$. This is the desired contradiction. The discriminant step explicitly excludes $p=3$.

## Scope

This proof concerns the specified triple. It imposes no restriction on other triples in the same dimension. The interpolation argument also applies to other flat Fourier pairs, but the constant-shift step uses this particular seed. No enumeration of cyclic roots or assumption on their number is used.
