# PC-1384 · A small positive thermal bath with a certified impurity marginal

## 1. Answer and computational model

Take finitely many system modes, arbitrary self-adjoint number-conserving system grand Hamiltonian $K_S$ (including interactions), and $r$ orthonormal system annihilators $d_i$ coupled linearly to free fermions. Include chemical potential in both one-particle energies and $K_S$. Write the hybridization as $\lambda\sum_i(d_i^\dagger a(v_i)+a^\dagger(v_i)d_i)$, with real $\lambda$. The matrix spectral measure $J_{ij}(dE)=\langle v_i,P_h(dE)v_j\rangle$ is positive with finite trace mass. We use the inner product linear in the second argument. First take support in $[-W,W]$, $\beta>0$. The continuous bath enters through moments alone. Results about cost below specify how those moments are supplied.

Let
$$
 S(dE)=J(dE)/(2\cosh(\beta E/2)),\qquad M_j=\int E^j S(dE),\qquad
 m=\operatorname{tr}M_0,\quad b=\beta W/2 .
$$

**Theorem.** From $M_0,\ldots,M_{2n-1}$, $n\ge1$, construct at most $rn$ auxiliary modes. Their system-operator trace in §4, with exact thermal weights, gives a positive density matrix $\rho_n$ with
$$
 D(\rho,\rho_n)\le \lambda^2\beta^2 m\ 2e^b\,2^{1-2n}\frac{b^{2n}}{(2n)!},
 \qquad D(\rho,\sigma)=\tfrac12\|\rho-\sigma\|_1. \tag{1}
$$
Replacing cosh by its degree $2q$ even series costs at most an additional
$$
 \lambda^2\beta^2 m e^{2b}\frac{b^{2q+2}}{(2q+2)!}. \tag{2}
$$
The remaining finite exponential can itself be certified. No smallness assumption on $\beta|\lambda|$ or interaction strength occurs. At fixed physical parameters and impurity, a class with polynomial-cost rational tilted moments admits bit cost $\exp(O(\log(1/\epsilon)/\log\log(1/\epsilon)))$ for trace distance $\epsilon$. Sections 4–5 specify the class and exhibit a two-active-spin continuous example with certified error below $10^{-8}$ where even a single outcome separates the exact state from second order by more than $0.02534$.

The starting point is Qingyun Qian's [#3046, Theorem 2](https://github.com/QingyunQian/OpenProblemHunter/blob/eaba411eb7149f813726e8ab67cd39e0e32d59d1/problems/PC-001384-fermion-mean-force/proof.md). We use that interpolation idea, sharpen its channel norm and choose the discretization and computation differently. All powers of the hybridization are retained in the compressed Gibbs state.

## 2. Transferring error to normalized states

For $0<s<\beta$ put
$$
 L(s)=\int \frac{e^{-sE}}{1+e^{-\beta E}}J(dE)=\int e^{(\beta/2-s)E} S(dE).
$$
The reverse contraction uses $L(\beta-s)$ with exchanged indices. One-sided endpoint values suffice. For two baths one has
$$
 D(\rho_1,\rho_0)\le \lambda^2\beta\int_0^\beta
             \|L_1(s)-L_0(s)\|_*\,ds, \tag{3}
$$
where the star means the sum of singular values on the channel space.

Here are the details including normalization. Work first on finite direct-sum one-particle spaces with couplings $\sqrt{1-u}\,v_i^0\oplus\sqrt u\,v_i^1$. Take an even system test operator $A$ of norm at most one. This suffices by gauge invariance and averaging. In the imaginary-time Duhamel series for the unnormalized thermal trace with insertion $A$, divide out the same free bath partition function for all $u$. The free bath is Gaussian. Pair its fields by Wick's rule. Each contraction is affine in $u$. Differentiate by marking one pair. The two marked endpoints $t>r'$ have opposite orientations. At separation $s=t-r'$ their coefficients, apart from signs and $\lambda^2$, are $\Delta L(s)$ or $\Delta L(\beta-s)^T$.

To see the resummation, move the two marked bath fields together, passing two odd factors at each whole intervening vertex, and remove the contracted pair. The parity sign at its own endpoints depends only on orientation. The other vertices, interleaved with the two remaining system letters at fixed times in all possible ways, are exactly the expansion of the full interacting thermal trace with those two letters inserted. This is the marked-line argument of #3046. The finite-bath series and differentiated pairing sum converge absolutely, since bounded contractions and free system traces give a constant to the power $2k$ times $(2k-1)!!/(2k)!$, with at most another factor $k$ upon differentiation. Free system traces are bounded by thermal Schatten Hölder.

For clarity on the channel improvement, decompose the **coefficient matrix at fixed endpoints** into unit rank-one terms with singular-value weights. Each term inserts two linear combinations of the $d_i$ or adjoints with coefficient vectors of Euclidean norm one, including any required conjugations. Both have operator norm one by CAR. For the full Hamiltonian $K$ the absolute trace of a product of these letters, $A$, and heat factors with lengths $s_j\ge0$, $\sum s_j=\beta$, is at most $\operatorname{Tr}e^{-\beta K}$ by Hölder with exponents $\beta/s_j$ and bounded letters. This bound survives division by the full partition function even for large interactions. Differentiating the denominator adds at most the same bound, using $A=I$ and $|\langle A\rangle|\le1$. This factor two cancels the half in $D$. The two orientations give weights $\beta-s$ and $s$ after reversing one argument. Integrating also over $0\le u\le1$ proves (3).

Thus atomic approximations on a bounded band converging weakly in the matrix measure give a unique limiting reduced state, by dominated convergence and completeness. Approximation by partition cell masses at representatives is one such discretization. This takes the restriction before the infinite bath limit. For any finite mass on the line one can first discard $|E|>W$ at cost at most
$$
 \lambda^2\beta\int_{|E|>W}\frac{\tanh(\beta E/2)}{E}\operatorname{tr}J(dE)
 \le \lambda^2\beta\,\operatorname{tr}J(\{|E|>W\})/W
$$
for $W>0$, by positivity and direct integration. The fixed-band complexity estimate need not survive a varying cutoff.

## 3. Positive matrix quadrature and removal of the thermal weight

Use the Hilbert space of vector polynomials of degree $<n$ with inner product $\int p^\dagger S q$, modulo zero norm. Let $B$ insert constant vectors, $X$ be multiplication by $E$ compressed to this space. Its dimension is the rank of the block Gram matrix $G=(M_{i+j})_{0\le i,j<n}$. It is self-adjoint in that metric with norm at most $W$. On any independent subset of monomials spanning the quotient, compute $X$ as $G^{-1}(M_{i+j+1})$ using the corresponding restricted matrices. Null vectors also pair to zero in the shifted form. Compute $B$ by expressing constants in this basis. Adjoint stars on operators below refer to this metric.

$X^jB$ is the actual monomial embedding through $j=n-1$. Splitting the power between two such embeddings gives $B^* X^k B=M_k$ through $2n-2$. Insert one multiplication between the two highest embeddings to obtain $2n-1$ as well. The measure $S_n=B^*P_X B$ is positive. Coupling vectors $(2\cosh(\beta X/2))^{1/2}Be_i$ therefore realize $J_n=2\cosh(\beta E/2)S_n$ on the same space. The sum of the ranks of all atom weights is at most $rn$. Singular matrices and repeated nodes cause no extra modes.

For $W>0$, interpolate $e^{(\beta/2-s)E}$ in $E$ at the $2n$ scaled Chebyshev roots. The absolute interpolation remainder on the band is at most
$$
 e^b\, 2^{1-2n} b^{2n}/(2n)!.
$$
Indeed the monic node polynomial is $W^{2n}2^{1-2n}T_{2n}(E/W)$ and the derivative of order $2n$ is bounded by $e^b(\beta/2)^{2n}$. Integration of the polynomial cancels, and each positive measure charges the scalar remainder at most $m$ times its supremum in nuclear norm. Apply (3). The zero-width case is exact. The same argument with a polynomial approximant to cosh in the *physical weights* uses $c_q(x)=\sum_{j=0}^q x^{2j}/(2j)!$. Then
$$
 0\le 1-c_q(x)/\cosh x\le e^b b^{2q+2}/(2q+2)!\quad(|x|\le b).
$$
Multiplication by the tilted exponential costs at most another $e^b$. This proves (2).

A separate certificate covers inexact moment data without a condition-number claim. For any actually realized positive physical rule on the band, tilt it to $\widehat S$ and let $d_j$ bound $\|M_j-\widehat M_j\|_*$. By expanding the exponential through $2n-1$, a valid replacement for (1)–(2) is
$$
 \lambda^2\beta^2\left[\sum_{j<2n}d_j(\beta/2)^j/j!
 +(m+\operatorname{tr}\widehat M_0)e^b b^{2n}/(2n)!\right].
$$
Only certified discrepancies of the realized rule belong here. A rounded, possibly indefinite moment array by itself supplies no certificate.

## 4. System operators, rational evaluation and cost

Replace the metric on the polynomial space by
$$
 G'=G\,2c_q(\beta X/2).
$$
Here $G$ denotes the restricted Gram matrix. This is positive definite, $X$ is still self-adjoint and its projectors do not change. Use the *unmodified* columns of $B$ as coupling vectors in the new metric. Their spectral measure is precisely the physical polynomial rule in §3. In particular rational moments need no algebraic root isolation.

Use exterior monomials $e_I$ in the auxiliary basis. Let $C_i$ wedge by column $B_i$, let $A_i$ contract using row $B_i^\dagger G'$, and let $D_X$ replace each occupied orbital by its image under $X$ and sum, with exterior signs. For example removal of the $k$th occupied factor has sign $(-1)^{k-1}$. With system first and parity $P=(-1)^{N_S}$ form the list of system operators
$$
 K_{IJ}=\delta_{IJ}K_S+(D_X)_{IJ}I+
 \lambda\sum_i[(A_i)_{IJ}d_i^\dagger P+(C_i)_{IJ}P d_i] .
$$
In this formula numeric entries have output index first. Starting from $Y_{IJ}=\delta_{IJ}I$, for $k=L,L-1,\ldots,1$ update simultaneously
$$
 Y_{IJ}\leftarrow\delta_{IJ}I-\frac{\beta}{k}\sum_R K_{IR}Y_{RJ},\qquad
 R_S=\sum_I Y_{II},\qquad \rho_{\rm out}=R_S/\operatorname{Tr}_S R_S .
$$
The last two operations are performed only after the loop. The recurrence computes the degree $L$ exponential by Horner's rule. The diagonal sum is the partial trace because these are operator *coordinates* using the dual basis, not matrix elements taken with bare nonorthogonal bras. All stored blocks act only on the system. The exact exponential may also be used. This construction already returns the state, with no free-energy scalar to fit.

A valid bound on $\beta\|K\|$ is
$$
 a=\beta(\|K_S\|+rnW+2|\lambda|\sum_i\sqrt{(B^\dagger G'B)_{ii}}).
$$
For even $L$ with $u=e^{2a} a^{L+1}/(L+1)!<1$, every exact weight is approximated with relative error at most $u$ by Taylor's theorem on $[-a,a]$. The finite output is positive. For weights $w_i$, approximate weights $w'_i$ and totals $Z,Z'$, the triangle inequality through $w'_i/Z$ bounds the normalized half-$\ell^1$ error by $u$. Partial trace contracts this distance. Add $u$ to (1) and (2). All spectral statements concern the physical Hilbert norm before passage to coordinates.

Here is a bit model where all costs are controlled. Keep system size and entries, $\beta,\lambda,W$ and $r$ fixed, with rational or complex rational input (real physical scalars), and assume exact rational real and imaginary parts of the tilted moments through order $j$ are available in time polynomial in $j+1$. For example take a positive matrix polynomial density for $S$ on a rational interval, with rational coefficients. This is a smooth family of genuine continua at the specified temperature. Given a fixed physical bath at other temperatures the moment oracle condition must be checked afresh. The bound on $a$ is $O(n+1)$ since $B^\dagger G'B\preceq 2\cosh(b) M_0$.

For $s=\log(1/\epsilon)$ large, $n,q=O(s/\log s)$ suffice by $k!\ge(k/e)^k$. $L=O(a+s+1)$ even suffices for the exponential, for example take $L+1\ge 2ea$ and $(L+1)\log 2\ge 2a+\log(3/\epsilon)$. Determinants of polynomial-sized rational Gram matrices have polynomial bit length by clearing denominators and bounding the products in their expansion. Rank selection and inversion can use rational elimination with minors, so the coordinates of $B,X$ have polynomial bit length. The same holds for $G'$ by powering over a common denominator. A common denominator for all entries of $\beta K$ can be formed from the polynomially many input coefficients of the one-body and system terms before copying them into exterior blocks. In the Horner loop the final denominator divides its $L$th power times $L!$. Products and intermediate sums have polynomial bit length as each step adds only $O(\log(\dim S_{\rm sys})+rn)$ bits for the number of terms, in addition to coefficient and denominator lengths. A final trace and division have the same property. Dense arithmetic thus costs at most $2^{O(rn)}\operatorname{poly}(s)$ for fixed system, proving the asserted subpolynomial dependence on $1/\epsilon$. This is an accuracy asymptotic, with exponential dependence possible on the number of modes or on bandwidth times inverse temperature.

## 5. Two active channels with a separated second-order answer

Fix $\mu=0,\ \beta=1,\ \lambda=3/2$,
$$
 K_S=4(n_\uparrow-1/2)(n_\downarrow-1/2),\qquad
 J(dx)=\tfrac12\cosh(x/2) I_2\,{\bf1}_{[-1,1]}(x)\,dx .
$$
Both spins exchange particles with independent baths. The physical density here is fixed as written. The tilt gives $S=I_2\,dx/4$. Spin-wise number conservation makes the reduced state diagonal. In [check.py](check.py), monomials of degrees $0,\ldots,n-1$ use scalar moments $1/(2(k+1))$ for even $k$ and zero for odd $k$. At $n=3,4$ the last column of $X$ represents $x^3\mapsto3x/5$ or $x^4\mapsto6x^2/7-3/35$, respectively, verified by the moments. The physical metric is computed with $q=4$.

Order orbitals as impurity then bath within each spin. Every hopping term is even within its spin, so no sign comes from the other spin. Compute in sectors of the two conserved numbers. The only nonquadratic part is a diagonal energy $+1$ for equal impurity occupations, $-1$ for unequal. Each spin hybridization has norm $|\lambda|\|B_i\|_{G'}$ by diagonalizing the two-orbital hopping into energies $\pm|\lambda|\|B_i\|_{G'}$. Thus $1+8+3\sqrt{2}<14$ suffices for $a$ since $\|B_i\|_{G'}^2\le\cosh(1/2)<2$. Use $L=92$, $e^{28}<3^{28}$ and $e^{1/2}<2$. Rational integer arithmetic yields the following rounded enclosures.

* Three modes per spin, largest sector 36. Trace distance at most $0.00000610594$.
* Four per spin, largest sector 100. Trace distance at most $0.00000000924$. The physical continuum double occupancy lies in $[0.13117974235,0.13117976083]$. The computed state has populations approximately $(0.13117975159,0.36882024841,0.36882024841,0.13117975159)$ in the empty, singly occupied and full sectors.

For an independent baseline let $u_0=1/[2(1+e^2)]$ be the free double probability. Relative to a bare state's unnormalized weight, its quadratic correction is $2\lambda^2 I_\pm$ with
$$
 I_\pm=\int_0^1 (1-t)e^{\pm2t} L_{11}(t)\,dt,\qquad
 L_{11}(t)=\tfrac12\sum_{k\ge0}\frac{(1/2-t)^{2k}}{(2k+1)!}.
$$
Indeed two ordered hops must flip and restore the same spin. The duration of the excursion is $t$, the placement length $1-t$, and the intermediate energy difference is $+2$ in the exponent for empty or full initial impurity, $-2$ for either single. The two bath orientations agree by reflection. There are two choices of spin. This second derivative commutes with the reservoir limit by the bounded kernel pair expansion of §2, uniformly convergent on compact coupling intervals.

Write $d=2\lambda^2u_0(1-2u_0)(I_+-I_-)$ and $c=2\lambda^2(2u_0 I_++(1-2u_0) I_-)$. The double probability through order two of the normalized state is $u_0+d$. Normalizing the truncated weights instead gives $u_0+d/(1+c)$. Their respective enclosures are $[0.15652142180,0.15652142183]$ and $[0.11142344618,0.11142344621]$.

For the baseline, integrate the series through $k=6$ multiplied by the degree-25 exponential polynomial, using $\int_0^1(1-t)t^jdt=1/((j+1)(j+2))$. The kernel error is at most $2^{-14}/14!$ by symmetric exponential interpolation at zero through degree 13 (Taylor remainder integrated against mass $1/2$). The exponential error including that in $e^2$ is at most $9\cdot2^{26}/26!$. The integrated product error is bounded by nine times the kernel error plus this last error, less than $10^{-14}$. The error of $u_0$ is also below $10^{-14}$. On $0\le u_0\le0.1$, $0\le I_\pm\le2$, each first partial derivative of either output has absolute value below 100 by the displayed formulas and $1+c\ge1$. The code allows $10^{-11}$ overall. Even this single measurement gives trace-distance lower bounds exceeding $0.02534$ and $0.01975$ for the two shortcuts.

[Source comparison and checks](review.md) specify scope and prior work. No claim about real-time return to equilibrium is needed.
