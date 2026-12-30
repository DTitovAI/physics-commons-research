# Identifying a continuum of collision strengths from one tensor power curve

Denis Titov · PC-91451 · proposed solution for review

## 1. The inverse statement

**Theorem.** For the kernel, abundance and calibration in [PC-91451](https://github.com/OpenRSI-Foundation/physics-commons/issues/14188), equality of the exact power on the positive half-line, at the prescribed sector fraction $1/2$ and known scale, implies equality of the two Borel probability measures on $[1,2]$.

The proof is for a **common** tensor perturbation. Put $c=4/5$, write $\langle\cdot\rangle$ for averaging over the product of the angular law $15(1-\mu^2)^2d\mu/16$ on $[-1,1]$ and the unknown law $\nu(db)$, and set
$$
 M_j=\langle b^j\rangle,\qquad
 w_p=\langle\mu^p\rangle=
 \begin{cases}15/((p+1)(p+3)(p+5))&p\text{ even},\\0&p\text{ odd}.\end{cases}
$$

We use the phase recovery of [Zhang and Cui, §§2–3, fixed version](https://github.com/DelicateNorman/tensor-interaction-spectrum/blob/dac7f596586404cc4f38ea342b6e5fc6549181c9/proof.pdf), abbreviated ZC. The rotation and contraction have a precursor in [Haoyu Sun’s forward analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/12350), also credited in ZC. Their §§4–7 recover five observables and distinguish mixtures of up to three atoms on each side. The point here is that one complex **exponent** at the small-parameter end is itself a function of the parameter. Its even Taylor coefficients give two real constraints at a time. The high orders require a uniform separation argument. The result is injectivity for exact data, with no stability claim. The obstruction in ZC §8 to uniform Hölder inversion still applies.

For clarity we recall why the real auxiliary amplitude is a datum. Use $D=t\partial_t$, $q=z/t$ and the system
$$
 DU=W,\qquad DW=-W+t^2U-c\langle R\rangle,\qquad
 DR=W+(\mu t-bq)R. \tag{1}
$$
Use $U(0)=1$, $W=O(t^2)$ and the causal memory
$$
 R(t,\mu,b)=\int_0^t e^{\mu(t-v)-bz(1/v-1/t)}U'(v)\,dv.
$$
Write $F(z)=\lim_{t\to\infty}2te^{-t}U(t)$. For $\Re z\ge0$ the optical factor is bounded by one. Rotation of the physical argument $x$ to $-it$ gives $F(ia)=Z_\nu(a)$ in the convention of the question. In this rotation the angular transform is $O(e^{|\Im x|}/(1+|x|)^3)$ by integration by parts. For $Y=xh$, variation of constants in $Y''+Y$ gives a uniform bound on $e^{-|\Im x|}(|Y|+|Y'|)$ on the quarter sector. Indeed after splitting the memory at half radius, the forcing divided by $e^{|\Im x|}$ is bounded by $C/|x|^2$ times one plus its running solution bound. Integrate the derivative of $e^{-ix}(Y'+iY)$ over a circular arc to see that its limiting value is unchanged. Local continuation uses the causal iteration in ZC §2, with contraction bound $r^2/10+ce^r/6$ on differences in the norm $\sup|h'/x|$ for small radius $r$.

On the real $t$ axis the same tail estimate gives holomorphy in the open right half-plane and continuity at finite boundary points. In the integral equation for $U'$ relative to $J=(\sinh t/t)'$, the response operator in the norm $\sup |U'/J|$ is dominated by its positive kernel at $z=0$. Applying it to $J$, the primitive of the response has coefficients $v_j$ in $t^{2j}/(2j+1)!$ with
$$
 v_0=0,\qquad v_j-v_{j-1}=\frac c{2j}\sum_{i=1}^j \frac{w_{2j-2i}}{2i+1}.
$$
This follows by integrating the monomials in the memory and using the free wave equation. Thus its norm is at most $c(\sum w_{2i})(1-\log 2)=1-\log 2<1/3$, where the first sum starts at zero. In particular $|F-1|<1/2$. The bounded harmonic function $\log |F|$ is determined by its boundary values $\frac12\log P_\nu(|a|)$ via the half-plane Poisson formula. Since $F$ is real positive at $z>0$, equal power gives equal $F(z)$ there.

## 2. An analytic reduction at the corner

On $\mathbb C^2\oplus C([-1,1]\times[1,2])$ the matrix in (1) is $B+V(t,q)$, with $B$ its value at the corner and $V$ a polynomial without constant term. The eigenvalues of $B$ are
$$
 0,\quad L=-\tfrac12+i\tau,\quad \bar L=-\tfrac12-i\tau,\qquad \tau=\sqrt{11/20}.
$$
Indeed $R-\langle R\rangle$ and $U-\langle R\rangle$ are constant for the corner equations, and the mean and $W$ form a two-dimensional damped oscillator. The two nonreal eigenvalues are simple and the splitting is semisimple with bounded projections. Use an eigenvector with $U=1$ for each simple eigenvalue.

There exist convergent operator power series $P(t,q)=I+O(t,q)$ and $C(z)=O(z)$, the latter block diagonal for this splitting, such that $X=(U,W,R)=P(t,q)Y$ reduces (1) to
$$
 DY=(B+C(tq))Y .
 \tag{2}
$$
In this calculation $D=t\partial_t-q\partial_q$ in the two variables. Here is a proof also covering the infinite-dimensional zero block. On a monomial $t^i q^j$ from block $\beta$ to block $\alpha$, the linear operator $D-[B,\cdot]$ multiplies by $i-j-\alpha+\beta$. The only zeros have $i=j$ and $\alpha=\beta$. On their complement the inverses are uniformly bounded, since there are just three spectral values and no nonzero integer differences. In the Banach algebra of series with norm the sum of coefficient norms times $\rho^{i+j}$, let $\Pi$ select the zero multipliers and let $T$ be the bounded inverse on the complement, zero elsewhere. For $H=P-I$, solve
$$
 C=\Pi(V+VH-HC),\qquad H=T(V+VH-HC).
$$
The right side is a contraction on a sufficiently small closed ball of pairs without constant term for small $\rho$ (Lipschitz constant bounded by a fixed multiple of $\|V\|+2\,\text{radius}$). This proves the claim, with $P$ invertible on a smaller bidisc. In particular all comparisons below can also be made by equating coefficients. Write $\lambda(z)=L+C_L(z)$ for the exponent on the first simple block.

Take a small fixed $q_0>0$ at the entrance $t=z/q_0$, and a small fixed $t_0>0$ at the exit $q=z/t_0$. Entrance data are analytic in $z$ at zero. In the variable $u=t/z$ the optical factor is $e^{-b(1/v-1/u)}$ for scaled earlier time $v$, the angular factor is $e^{\mu z(u-v)}$, and the free forcing is $z^2u^2U$. On a short initial interval the regular equation is contractive as in §1, uniformly for bounded $z$, then one uses ordinary Volterra iteration up to $1/q_0$. Exit data map to $F$ by a bounded analytic functional near $z=0$. In the propagation from $t_0$ onward the optical factors are uniformly bounded by $e^{2|z|/t_0}$. Even arbitrary continuous initial memory contributes at most $C\|R(t_0)\| e^t/(1+t)^3$ after averaging. The tail estimate of §1 therefore applies in operator norm on a small parameter disc.

For small positive $z$, (2) consequently gives the exact representation
$$
 F(z)=l(z)\exp[-(B+C(z))\log z]\,r(z) \tag{3}
$$
with analytic entrance vector and exit functional, absorbing the fixed flight factor from $t_0q_0$. The scalar on the $L$ block takes the form $f(z)z^{-\lambda(z)}$. We next prove $f\not\equiv0$ for **every** admissible law.

If this holds, (3) determines $\lambda(z)$. Expand the zero block in integer powers times polynomials in $\log z$ and the other two blocks in the same way with additional factors $z^{-L},z^{-\bar L}$. This gives asymptotic expansions to every finite order since $C=O(z)$ and $z|\log z|\to0$. At a fixed real power of $z$, polynomial multiples of the distinct frequencies $1,e^{\pm i\tau\log z}$ have unique coefficients modulo $o(1)$, by dividing by the greatest log power and averaging in $-\log z$ against each frequency, then descending. Thus all coefficients agree for equal data. On the chosen block the log-free series is $f$ and the series linear in $\log z$ is $-f(\lambda-L)$. Formal division recovers $\lambda$ even when $f$ has a zero at zero.

## 3. A nonzero entrance coefficient

The regular inner solution has $U=1+z^2 H(q)+O_q(z^3)$ at fixed $q>0$. Its order-two equation is
$$
 q^2 H''=q^{-2}-c\int_q^\infty L_\nu(v-q)(-H'(v))\,dv ,
 \qquad L_\nu(s)=\langle e^{-bs}\rangle.
$$
We show that $H$ contains a nonzero $q^{-L}$ term at zero. Set
$$
 H(q)=\int_0^\infty e^{-qy}\frac{g(y)}{y^2}\,dy,\qquad
 S(y)=\left\langle\frac1{y+b}\right\rangle .
$$
The needed equation for $g$ is
$$
 g''+c S(y)g/y=y,\qquad
 g(y)=y^3/6-c\int_0^y(y-x)S(x)g(x)/x\,dx . \tag{4}
$$
Indeed $q^{-2}$ is the Laplace transform of $y$ and the memory transforms the derivative density $g(y)/y$ by multiplication by $S(y)$. The integral operator in (4) has norm at most $c/6$ in $\sup |g(y)|/y^3$, since $S(x)\le1/x$. Iteration preserves $0\le g\le y^3/6$. This also verifies convergence of the transforms, the regular entrance condition at $u=1/q=0$ and hence identification by uniqueness.

Infinity is a regular singular end for the homogeneous equation in (4), with exponents $1+L,1+\bar L$. Since $S$ has a convergent series in $1/y$ for $|y|>2$, the Frobenius solutions have leading terms $y^{1+L},y^{1+\bar L}$ and convergent inverse-power factors with leading coefficient one. Neither their difference nor either exponent is an integer. The particular Laurent solution is
$$
 g_*(y)=\frac{y^3}{6+c}\left(1-\sum_{j\ge1} d_j(-1/y)^j\right),\qquad
 d_j=\frac{c}{(3-j)(2-j)+c}\left(M_j-\sum_{i=1}^{j-1}d_i M_{j-i}\right). \tag{5}
$$
This follows by direct substitution. The bracket $F_j$ in (5) is nonnegative by induction. Indeed the successive ratios of the moments are increasing by Cauchy–Schwarz, so $F_{j+1}\ge (M_{j+1}/M_j) F_j-d_j M_1\ge0$. In particular $0\le d_j\le c\,2^j/((3-j)(2-j)+c)$, justifying convergence even at $y=2$.

Here is a uniform test separating the regular and particular solutions at $y=2$. From (4) using $S(x)\le1/(x+1)$ and $g(x)\le x^3/6$,
$$
 g(2)/8\ge (1-c/9)/6
$$
since $u/(u+1/2)\le 2/3$ on $[0,1]$ gives $\int_0^1(1-u)u^2/(u+1/2)\,du\le 1/9$. Put $m=M_1$, $v=M_2-m^2$. Then $d_1=2m/7,\ d_2=v+5m^2/7$, and
$$
 d_3=\langle(b-m)^2(b+m)\rangle-d_1v\le(2+5m/7)v .
$$
For $j\ge5$ discard the nonpositive terms from $i=3$ onward in $F_j$. The remaining expression is $\langle b^{j-2}(b^2-d_1 b-d_2)\rangle$. The quadratic is $(b-m)(b+m-d_1)-v$. Thus
$$
 F_j/2^j\le (2+5m/7)(m-1)(2-m)/4,
$$
using $(b-m)_+\le (b-1)(2-m)$. The sum over odd $j\ge5$ of $c/((3-j)(2-j)+c)$ is below $1/4$ by summing through 29 and bounding the remaining sum by $c/27$. As $v\le(m-1)(2-m)$ and the combined upper coefficient of $v$ is positive, this gives
$$
 (6+c)g_*(2)/8
 \le 1+m/7-5m^2/28+
 \left(\frac{3}{16}\frac{24}{7}-\frac14\right)(m-1)(2-m)
 <1.01 .
$$
The last quadratic test and $1.01/(6+c)<(1-c/9)/6$ use only rational arithmetic.

Hence both conjugate coefficients of the real homogeneous remainder are nonzero. In $H$ their leading contributions are nonzero multiples of $\Gamma(L)q^{-L}$ and its conjugate. For example subtract the value at zero in the integral over $y>3$ of $e^{-qy}y^{L-1}$ and rescale. The integral of $(e^{-u}-1)u^{L-1}$ is $\Gamma(L)$ by parts. The next homogeneous terms change by $O(q)$, and the Laurent part contributes only integer powers and logarithms, as is also seen by integrating the terms through $j=3$ and bounding the rest.

To connect this test to (3), propagate the analytic entrance vector at fixed $q\le q_0$ by $(q_0/q)^{B+C(z)}$ and multiply by $P(z/q,q)$. The order-zero entrance is the constant vector $e=(1,0,0)$ and the order-one coefficient is zero. Indeed $P(0,q)e=e$, and the terms of $P(t,q)e$ with $t$-degree one vanish by the coefficient recursion, since $Ve$ starts at $t^2$. At order two, the zero block can supply only integer powers and logarithms of $q$. The two simple blocks are the only sources of fractional powers, with $U$ component one at $P(0,0)$. Thus the entrance projection onto $L$ has a nonzero coefficient of order two.

## 4. Elimination of memory and the outgoing coefficient

Take the simple-block solution $t^{\lambda(z)}P(t,q)e_L$ from (2) and normalize its scalar $U$ so that the sum of diagonal terms in its analytic factor is 1 (the multiplier is analytic in $z$ and equals one at zero). A monomial $t^s$ in $U$, including its exponent, contributes to the mean memory after $p$ direct and $j$ inverse steps a term in $z^j t^{s+p-j}$ with multiplier
$$
 (-1)^j w_p M_j {p+j\choose j}
 \frac{s}{\prod_{v=-j}^{p}(s+v)} .
 \tag{6}
$$
Indeed the last equation of (1) is solved coefficientwise by $e^{\mu t+bq}D^{-1} e^{-\mu t-bq}D U$. No denominator vanishes near $L$. Equivalently expand the exponential kernel and use the beta integral $s\,\mathrm B(s-j,p+j+1)/(p!j!)$ first for $\Re s>j$, then use its rational identity. This calculation has no arbitrary homogeneous memory since on this block $D$ is invertible coefficientwise.

Multiply scalar coefficients of index $k$ (power $s=\lambda+k$) by $\Gamma(s+1)/\Gamma(\lambda+1)$. The row of index $k$ has diagonal $s(s+1)+c$, a direct $-s(s-1)$ from index $k-2$, and the remaining memory transitions from exponent $s$ to $s'=s+p-j$ are
$$
 c(-1)^j {p+j\choose j}w_p M_j
 \big[(s-j)_j(s'+1)_j\big]^{-1}.
 \tag{7}
$$
Here $(u)_j$ is the rising factorial, and $(p,j)=(0,0)$ is already on the diagonal. For $z=0$ define $s_a=L+a$. The right vector $H_a$ in this normalization has $H_0=1$, vanishes on negative and odd indices and satisfies for positive even $a$
$$
 (s_a(s_a+1)+c)H_a=s_a(s_a-1)H_{a-2}
       -c\sum_{j=2,4,\ldots,a}w_j H_{a-j}. \tag{8}
$$
The use of $H_a$ here is separate from the function $H(q)$ of §3. The left vector, normalized to one at 0, has value $\overline{H_b}$ at index $-b$ for $b\ge0$, zero elsewhere. This follows by transposing the triangular equations using $L+\bar L=-1$.

We will verify in §6 that $(s_a+1)H_a$ has a nonzero limit $h_\infty$ along the even integers. Consequently the analytic exit functional on the $L$ mode at zero is nonzero. Indeed
$$
 U(t)=t^L \Gamma(L+1)\sum_{a\ge0,\ a\ {\rm even}}
                 \frac{(s_a+1)H_a}{\Gamma(a+L+2)}t^a .
$$
The series converges for every positive $t$ and continues the local solution. This follows directly from the bounded normalized coefficients and (6) at $j=0$ (the memory series for each $\mu$ converges by the same factorial bound times a polynomial). By the gamma ratio asymptotic, $2te^{-t}U(t)\to\Gamma(L+1)h_\infty$. To see this, sum against Poisson weights of mean $t$ on the even integers. Their mass tends to $1/2$, the factor $t^{L+1}a!/\Gamma(a+L+2)$ tends uniformly to one for $|a-t|\le t^{2/3}$ and the complementary exponential tail beats the polynomial bound. This completes the two visibility checks subject to §6.

## 5. Two columns at each even order

Only equal direct and inverse degrees can enter the diagonal equation, after eliminating the off-diagonal indices. Each direct degree is even after angular averaging. More explicitly, in (7) arrange terms by their nonnegative bidegrees $(p,j)$, the $t^2$ term having degree $(2,0)$. A path of transitions of total degree $(i,j)$ lands at $i-j$. Off index zero divide by $(i-j)(i-j+2L+1)$ at leading order. On the diagonal solve for the new exponent coefficient by division by $2L+1$. All smaller exponent coefficients enter as diagonal-degree insertions. This is a finite recursion in each rectangle, with diagonal scalar normalization as above. It proves that odd Taylor orders vanish and that the coefficient at order $m$ is a polynomial in moments of total weight $m$ when $M_i$ has weight $i$.

For even $m\ge4$, the only as yet unknown terms of the order-$m$ equation are
$$
 A_m M_m+B_m M_1 M_{m-1}.
$$
For $m=2$ they are $A_2M_2+B_2 M_1^2/2$. The term $(2L+1)[z^m]\lambda$ is known from (3). In the two indicated columns all transitions may be evaluated at $L$ since smaller nonconstant exponent terms cost at least two inverse steps.

For odd $n\ge-1$ define two sequences $P_n,T_n$ (zero below $-1$). These are the right response to a single unit $M_1$ insertion, and the conjugate of the reflected left response. For $X=P,T$ set
$$
\begin{split}
 (s_n(s_n+1)+c)X_n&=s_n(s_n-1)X_{n-2}
 -c\sum_{j=2,4,\ldots,n+1} w_j X_{n-j} +c Z^X_n,\\
 Z^P_n&=\sum_{j=0,2,\ldots,n+1}
 \frac{(j+1)w_j H_{n+1-j}}{(s_{n+1-j}-1)(s_n+1)},\\
 Z^T_n&=\sum_{j=0,2,\ldots,n+1}
 \frac{(j+1)w_j H_{n+1-j}}{s_{n+1-j}(s_n+2)} .
\end{split} \tag{9}
$$
The first denominator is from (7) with one inverse step. Transposition and conjugate reflection replace input and output by $-1-s_{\rm out},-1-s_{\rm in}$, giving the second denominator. All intermediate sites with one inverse step have odd index, hence no resonant site.

For clarity, the large insertion with $j$ inverse steps, input index $a$ and output index $-b$, costs $p=j-a-b$ direct steps. Dropping the moment itself, (7) becomes
$$
 K_j(a,b)=\frac{c{j+p\choose p} w_p}
                  {(\bar L+2-a)_j (L+1-b)_j} . \tag{10}
$$
Terms with negative $p$ are absent. Thus $A_m$ is the sum of $H_a K_m(a,b)\overline{H_b}$. For $B_m$ use $K_{m-1}$ and the two pairs $(P,H)$ and $(H,T)$ instead of $(H,H)$, conjugating the second factor. This counts paths by whether the unit insertion occurs before or after the large one. At $m=2$ each such path has been counted twice. These formulas follow also by multiplying the order equation by the left vector of (8), which cancels all zero-inverse-step terms except the solvability condition. At each fixed order only finitely many entries can reach index zero.

Here is a common grid for both sums. In the rest of the proof $a,b,p$ are **nonnegative even indices** with $a+b+p=m$. Put
$$
 d(a)=\frac{1}{(L+1)_a(\bar L+1)_{m-a}},\quad
 W_{ab}={m+p\choose p}w_p |d(a)d(b)|,\quad
 e^{i\theta_{ab}}=\frac{d(a)\overline{d(b)}}{|d(a)d(b)|},\quad k=\frac m{m+p}.
$$
Use $J_a=(s_a+1)H_a$, $P'_a=s_a P_{a-1}$ and $T'_a=s_a T_{a-1}$, where primes here are labels. Then
$$
 -A_m/c=\sum W_{ab}e^{i\theta_{ab}}
 \frac{s_a J_a\overline{J_b}}{(s_a+1)(m-s_a)(b-L)}, \tag{11}
$$
$$
 B_m/c=\sum W_{ab} k e^{i\theta_{ab}}
 \left[
 \frac{(s_a-1)(m-b+L)}{(m-s_a)(b-L)}
 P'_a\overline{J_b}+
 \frac{s_a}{s_a+1}J_a\overline{T'_b}
 \right]. \tag{12}
$$
Indeed the inverse rising-factorial product in (10) for $j=m$ is $-d(a)\overline{d(b)}s_a/(m-s_a)$. Shifting the input to $a-1$ for $K_{m-1}$ gives the additional factor $k(1-s_a)(m-b+L)$, and shifting the other index to $b-1$ gives $k(m-s_a)(L+1-b)$. This explains both signs.

## 6. Bounds on the three sequences and the finite calculation

Here are details of the finite part so that both the assumptions and the exact arithmetic can be checked. Define
$$
 h=.22458+.83932\,i\tau,\quad
 u=-.33188-.31446\,i\tau,\quad
 v=.35327-.39090\,i\tau.
$$
They obey $.66<|h|<.67$, $|u|<.41$, $|v|<.46$ and
$$
 .056<\Im(u+\bar v)<.057,\qquad \Re(u+\bar v)=.02139 .
$$
The finite enclosures in [check.py](check.py) use (8)–(9) in the basis $1,i\tau$ with outward rounding to multiples of $10^{-42}$ after every interval product and on rational input. For even $0\le a\le600$, all three $|J_a|, |P'_a|, |T'_a|$ are below 1 and for $100\le a\le600$ they are respectively below $.70,.30,.34$. At $a=600$ their complex values are within $.0001$ of $h,hu,hv$, respectively.

For every even $a\ge600$ we claim
$$
 |J_a/h-1|,\quad |P'_a/h-u|,\quad |T'_a/h-v| < .002. \tag{13}
$$
For any of the sequences $Y_n=H_n,P_n,T_n$ at its own parity, subtract consecutive values of $(s_n+1)Y_n$ using (8)–(9). The difference is
$$
 \frac{c}{s_n}\left(Z_n-\sum_{j\ge0,\ j\ {\rm even}} w_j Y_{n-j}\right)
$$
with $Z_n=0$ in (8) and with zero extension below the starting index. The sum includes $Y_n$ itself. For the following induction first use the previous bounds through $n-2$. The $j\ge2$ portion for $n\ge601$ is at most $.37/n$. For $j\le n/2$ use $|Y_{n-j}|\le 1.4/n$ and $\sum_{j\ge2}w_j=1/4$. For $j>n/2$ use $w_j\le120/n^3$ and $\sum_{\ell=-1}^{\lfloor n/2\rfloor}1/|s_\ell+1|\le 4+\log n$.

In (9), $|Z_n|\le .1/n$. For $j\le n/2$, use $|H_{n+1-j}|\le 1.4/n$, the two denominator moduli at least $n/2-1$ and $n$, and $\sum (j+1)w_j\le 5$ (by summing $15/((j+3)(j+5))$ over even $j$). For larger $j$ use $(j+1)w_j\le60/n^2$, the first denominator modulus at least $.89$, the second at least $n$, and the same harmonic bound. Compute $H$ before the other two at each step.

Writing $\Delta$ for the modulus of the difference, $|Y_n|\le(.70+\Delta)/n$. Therefore
$$
 \Delta\le \frac{.8}{(n-.5)n}(1.17+\Delta)\le \frac{1}{n^2}
$$
where the last bound follows by solving the first inequality. The sum over either parity starting at 601 is less than $.00084$ by integral comparison. Together with the enclosures at 600 this preserves the three induction bounds strictly and proves (13). In particular $J_a$ converges to a nonzero limit as needed in §4.

For even $2\le m\le4094$ the test is
$$
 A_m\overline{B_m}-\overline{A_m}B_m\ne0 . \tag{14}
$$
All entries in (8)–(12) before taking moduli lie in $\mathbb Q(L)$ with $L^2+L+4/5=0$. [finite.cpp](finite.cpp) evaluates the original rational expressions, using $d(a)\overline{d(b)}$ directly. It reduces both columns at the two different roots of this polynomial in one prime field. For each $m$ a nonzero determinant of the two resulting rows proves (14). All denominators used in division are checked for invertibility, and the polynomial and primality are checked directly. In the program the two terms for the odd insertion use indices $a-1,b-1$ separately. The vectors in the inner loop store the separated factors before summation over $a,b$. Each inner integer accumulator is bounded by $2049(1100000)^2$, and the final unreduced sums by twice this bound. Run the Python check to compile and execute this part too. The [recorded output](check.txt) covers all 2047 finite orders.

There is a short independent test of the algebra. For the first ten even orders [check.py](check.py) uses (6) directly, with no scaling or left vector. At bidegree $(i,j)$ it adds the incoming transitions and the negative direct term from $(i-2,j)$. Away from zero it divides their negative sum by $(i-j)(i-j+2L+1)$. Restrict the nonzero inverse steps successively to the three lists $(m)$, $(1,m-1)$ and $(m-1,1)$. At $(m,m)$ take the undivided row. The first result is $A_m$ and the other two sum to $B_m$, including the double count for $m=2$. Both reductions are compared against the compiled calculation. This is a diagnostic of the column formulas, separate from the argument at arbitrary order.

## 7. Uniform separation from order 4096 onward

Here the estimates are intentionally loose. Let $\mathbb E$ normalize the symmetric weights $W_{ab}$ for even $m\ge4096$. Call an index pair central if
$$
 .15m\le a,b\le .44m .
$$
Write $\Delta=a-b$. The bounds we use are
$$
 m^2\mathbb P(\text{outside})<10^{-10},\qquad
 \mathbb E\Delta^2\le m . \tag{15}
$$

**Tail estimate.** The weights without the factors $w_p$ and the gamma corrections are proportional to
$\binom ma\binom mb\binom{m+p}p$. Up to a common factor these are the probabilities of three independent variables at $a,b,p$, the first two binomial $(m,1/4)$ and the last with probabilities $\binom{m+p}p(2/3)^{m+1}(1/3)^p$, restricted to the indicated even grid. The factors $j!/|(L+1)_j|$ lie between 1 and $\sqrt{j+1}$ by taking successive ratios. Thus the corrections on removing the common factorials are between $(m+1)^{-3}$ and $(m+1)^2$, including $w_p$.

Take $a=b$ an even integer nearest $m/4$. Both binomial probabilities are at least $1/[4(m+1)]$ and the third is at least $1/[16(m+1)]$. For the latter use $2/3$ times the binomial $(m+p,1/3)$ probability at $p$, where $|p-m/2|\le2$. In each case a mode has probability at least the reciprocal of the support size and the chosen point is within two steps of a mode, each step losing at most a factor two by the adjacent probability ratio. The binomial Chernoff exponents at $.15,.44$ relative to $1/4$ are both greater than $.029$ by $x\log(4x)+(1-x)\log(4(1-x)/3)$. The outside probability is therefore at most $1024(m+1)^8 e^{-.029 m}$, which gives the first bound.

**Difference estimate.** At fixed $a+b$ extend the weights $v_\Delta=W_{ab}$ by zero on the same progression of step 4. For the absolute values of $d(j)$ the consecutive ratio is
$$
 \rho(j)=\frac{\sqrt{(m-j-1/2)^2+\tau^2}}{\sqrt{(j+1/2)^2+\tau^2}}.
$$
On $[0,m-1]$ the negative logarithmic derivative is at least $3.5/m$. Indeed for both arguments $x=j+.5,m-j-.5$ at least 4, use $x/(x^2+\tau^2)\ge .96/x$ and $1/x+1/(m-x)\ge4/m$. If one is smaller, its summand alone suffices. Consequently for $\Delta+2\ge0$ the ratio $v_{\Delta+4}/v_\Delta$ where defined is at most $\exp[-7(\Delta+2)/m]$, by comparing $\rho(a)\rho(a+1)$ to $\rho(b-1)\rho(b-2)$. Reflection handles the other side.

Sum $(\Delta+2)(v_\Delta-v_{\Delta+4})$ on each progression. Its sum is $4\sum v_\Delta$ and each summand is nonnegative. For $|\Delta+2|\le .30m$ each is at least
$$
 \frac{2.4}{m}(\Delta+2)^2(v_\Delta+v_{\Delta+4}),
$$
since $\tanh x\ge .70 x$ on $[0,1.05]$ by concavity and the endpoint. Both adjacent steps count for every central pair, yielding $\mathbb E[\Delta^2\,1_{\rm central}]\le 4m/4.8$. The outside bound gives (15).

**Comparing the two sums.** Below let $E$ denote expectation conditional on the central grid. Define
$$
 G=\frac{m^2}{(m-a)b},\qquad R=\frac{a(m-b)}{(m-a)b},\qquad x=\Delta/m .
$$
Use $G'$ for the value with $a,b$ exchanged. On this grid
$$
 2.67<G<12,\quad
 \frac{|G-G'|}{G+G'}\le4|x|,\quad
 0\le (R+R^{-1})/2-1\le31x^2,\quad
 |R-R^{-1}|/2\le 8|x| .
$$
For example the middle quadratic coefficient is $1/[2u_1u_2(1-u_1)(1-u_2)]$ for $u_1=a/m,u_2=b/m$. The last coefficient is $(G+G')/2$, separately convex in each variable so bounded at the corners. Take an antisymmetric representative of the phase by summing arguments of $d(j+1)/d(j)$ between the two indices. Then $|\theta_{ab}|\le6.4|x|$ by $\arctan y\le y$ and $\tau(1/.15+1/.56)<6.4$.

First restrict (11)–(12) to the central grid. Normalize $-A_m$ by multiplying by $m^2/(c|h|^2\sum_{\rm central}W G)$ and $B_m$ by $1/(c|h|^2\sum_{\rm central} W k)$. Use the same normalizations for the full sums, called $\mathcal A,\mathcal B$. These are positive real rescalings apart from the indicated sign.

In the first normalized sum the central integrand apart from $e^{i\theta}$ with probability proportional to $WG$ differs from one by at most $.009$. Its factors are $J_a/h,\overline{J_b/h},s_a/(s_a+1),(m-a)/(m-s_a),b/(b-L)$. Bound deviations by $.002,.002,1/a,1/(m-a),1/b$, respectively, and expand the product. Write $E_G,E_k$ for normalized central averages with the extra factors $G,k$. By (15),
$$
 E_G x^2\le 4.51/m,\qquad E_k x^2\le 2.01/m .
$$
Hence $1-\Re E_G e^{i\theta}\le20.48\cdot4.51/m$ and $|\Im E_G e^{i\theta}|\le4\cdot6.4\cdot4.51/m$ by interchange.

For the second normalized sum the two central terms, after factoring out $e^{i\theta}$ and using $E_k$, differ from $Ru,\bar v$ by at most $.0055R,.004$ respectively. Indeed the rational multiplier in the first term divided by $R$ is
$$
 \frac{s_a-1}{a}\frac{m-b+L}{m-b}
 \frac{m-a}{m-s_a}\frac b{b-L}.
$$
Bound the four deviations by $1.68/a,1/(m-b),1/(m-a),1/b$ and use (13), $|u|<.41$. In the second term only $s_a/(s_a+1)$ remains besides the sequence factors. Symmetry and the bounds above give
$$
 E_k R\le1+31E_k x^2,\quad
 |E_k e^{i\theta}-1|\le20.48 E_k x^2,\quad
 |E_k R e^{i\theta}-1|\le(31+20.48+8\cdot6.4) E_k x^2 .
$$
In the last inequality use the symmetric part of $R$ for the cosine and the antisymmetric part for the sine.

The omitted terms in each normalized sum are bounded by $10^{-6}$. For (11) use the sequence bounds of one, $|s_a/(s_a+1)|\le1$ and both denominator moduli at least $.89$. For (12) additionally bound the numerator moduli by $m+2$. Apply (15) and $k\ge1/2$. Combining the estimates gives
$$
 \Re\mathcal A>.96,\qquad |\Im\mathcal A|<.04,\qquad
 |\mathcal B-(u+\bar v)|<.036.
$$
In particular $\Im\mathcal B>.020$ and $|\Re\mathcal B|<.058$. The columns are independent over the reals. This proves (14) for all remaining even orders.

## 8. Conclusion

By §§2–4 and 6 the data determine $\lambda(z)$ as a germ. At the second order (14) gives $M_2$ and $M_1^2$, hence $M_1>0$ is determined. At each higher even order $m$ the same test determines $M_m$ and $M_1 M_{m-1}$ after subtracting the already known terms. Induction gives every moment. Polynomials are dense in $C([1,2])$, so the two probabilities agree. No discrete-species approximation or interchange of the abundance parameter with the measured scale enters the proof. $\square$
