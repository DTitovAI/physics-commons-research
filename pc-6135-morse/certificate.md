# Part II. A sign certificate on two half-lines

This is the computer-assisted part of [Part I](proof.md). The source is [verify.py](verify.py). Execute `python3 -I -B verify.py`. The optional second computation `python3 -I -B verify.py --audit` uses a different initial cover, twice the spatial resolution and five extra decimal places. Both run from scratch with standard Python integers, without precomputed coefficients.

## 1. Lemma and notation

Use $L=2\pi/\sqrt3$ and the profile Fourier transform $T$ of Part I. For each real $t\ge L$ and for either input $W$ from (5) of Part I, with argument $u=t$, there exists a radial real Schwartz function $\Phi$ such that
$$
R=W-\Phi,\qquad S=T\Phi
$$
have double contact (value and derivative zero) at every positive integer in the residue set $\mathcal N$ of Part I. They are strictly positive elsewhere on $s>0$. At zero, A has $R(0)>0,S(0)=0$, B has $R(0)=0,S(0)>0$.

Write $W(s)=(a+v(s-1))e^{-t(s-1)}$, $d=W'(1)=v-ta$. Set $p,q,w$ equal to the sums over positive lattice norms of $1,n,n(n-1)$ respectively, weighted by $e^{-t(n-1)}$ including multiplicities. With $r=e^{-t}$ the parameters are
$$
\begin{array}{c|ccc}
 &a&d&v\\\hline
 A&-1&-t^2w/(q-tw)&d-t\\
 B&(1+c)v&-1&1/(t(1+c)-1)
\end{array}
\qquad c=\frac{r((t-2)q+tw)}{1+r(p-tq)} .
$$
For $t\ge3.627$, $q\ge6$, $q<6.02$, $w<0.03$, $tw<0.11$, $rtq<0.60$, $c>0$. These follow by summing through 18 and bounding the rest as below, using monotonicity of the exponential terms multiplied by $t$. For example the first two nonzero terms of $w$ are $36r^2+72r^3$. Thus the denominators are positive. The calculation covers the slightly larger interval starting at $3.627$. The moment sums through 18 have multiplicities $6,6,6,12,6,6,12,6$ at $1,3,4,7,9,12,13,16$. For higher indices bound the multiplicity by $16n$ by enclosing $(j,k)$ in the square of radius $\sqrt{2n}$. The remainder of any of the three sums is at most $\sum_{n\ge19}16n^3(0.027)^{n-1}<10^{-21}$.

## 2. Two finite periods and the infinite correction

Let $I$ be the 15 residues in Part I, including zero. Set
$$
P(s)=\prod_{i\in I}(2\sin(\pi(s-i)/36))^2,\quad
\sigma=.34\pi,\quad \tau=.54\pi,\quad \eta=.48\pi .
$$
Using all 30 residues modulo 72 instead gives the identical product, by pairing sines 36 apart. For period $p_0=36$ or $72$, $k=\pi/p_0$, use
$$ C_j=k^2P(s)\csc^2(k(s-j)),\qquad D_j=kP(s)\cot(k(s-j)). $$
Removable expressions are understood throughout. For a head index $j=1,\ldots,31$ in $\mathcal N$ use period 36 and rate $h_j=\tau$. For $36\le j\le67$ in $\mathcal N$ use period 72 and rate $h_j=\eta$. There are 29 head indices. For checking the frequency convention, write $x=k(s-j)$. Removal of the factor $4\sin^2 x$ from the product replaces it by $4k^2$ in $C_j$ and $2k\sin(2x)$ in $D_j$. The coefficient of $e^{-2ix}$ in the latter factor is $ik$. Their unknown basis pairs are $e^{-h_j s}(C_j,D_j)$. Add two fixed terms on each side, with $l=-d-\sigma a$:
$$
3.94\,l\,e^{-\tau s}C_0\quad\text{(period 36)},\qquad
\mp .054\,l\,e^{-\sigma s}P(s).
$$
The minus sign belongs to $U$, the plus to $V$. For $j\in\mathcal N,\ j\ge72$ the tail pairs on each side are
$$ e^{-\sigma s}\left(P(s)/(s-j)^2,\ P(s)/(s-j)\right). $$
Take the sums $U,V$ of the indicated functions on their respective sides and set $\Phi=U+TV$, $T\Phi=V+TU$. The basic trigonometric Gaussian interpolation mechanism is from the OpenAI and Colbrook works cited in Part I. The second period delays all direct tail aliases of the slower head group to at least 108. We derive the required error bounds here.

At each head node $n$, evaluate the value and derivative multiplied by $e^{h_n n}$ (the derivative is taken before weighting). The direct and transformed matrices for the 58 adjustable coefficients are $D,F$. Each term $z$ in a complex exponential $e^{-zs}$ transforms to rate $L^2/z$ and multiplier $L/z$. Thus these matrices need only elementary functions. The block matrix has diagonal blocks $D$ and off-diagonal blocks $F$. `system` encloses both inverses $(D\pm F)^{-1}$, each in column-sum norm below 100. Consequently the block inverse norm is below 200 by adding and subtracting the two equations. Solve with right sides $W,0$ in the two components, subtracting the samples of the fixed terms. The **finite approximation** sets the right-side samples of $W$ at $n\ge25$ to zero and starts with zero tail coefficients. It retains the equations, including those rows.

The finite code encloses, in sum norm over both sides, the first group including origin pins by 390, the second group by .99, and each slow coefficient in absolute value between .030 and .100, with the signs stated above. The first 20 inputs (unscaled $a,d$, then weighted samples through 21) have sum norm at most 40. These checks use the complete parameter cover in §5. For the omitted samples, $|a|\le1$, $|d|\le1$, $|v|\le t+1$, whence
$$
 e^{h_n n}(|W(n)|+|W'(n)|)\le 2n(t+1)^2 e^{t-(t-\tau)n}.
$$
For $n\ge25$ the maximum is at $t=3.627$. Summing even over all integers from 25 gives less than $10^{-15}$. For B the bound $|a|\le1$ also follows at once from $a=1/(t-1/(1+c))$. The change in the head from restoring these samples alone has norm below $2\cdot10^{-13}$.

## 3. The exact infinite solve

All coefficient spaces here have sum norm. Write $Q_n=P''(n)/2$, $\delta_n=P'''(n)/(6Q_n)$. The finite product tests give $Q_n>.15$, $|\delta_n|<3$. At a tail node $n$ apply the jet map
$$
J_n f=\frac{e^{\sigma n}}{Q_n}\big(f(n), f'(n)+(\sigma-\delta_n) f(n)\big).
$$
It is the identity on the direct pair at $n$ and zero on every other direct tail pair.

The sum of absolute complex amplitudes of $P$ is below 160. Its frequencies have absolute value at most $\Omega=5\pi/6$. Each undamped tail function is a Fourier integral with total variation at most 1000 on $[-\Omega,\Omega]$. For division by $s-n$ use the integral of the first derivative between $n$ and $s$, and for division by $(s-n)^2$ use the integral of the second derivative with weight $1-u$ on $[0,1]$. The vanished jets justify these formulas, giving bounds $160\Omega$ and $80\Omega^2$. Thus transformed amplitudes have total variation at most 4000, rates of modulus below 13 and real part at least
$$ L^2\sigma/(\sigma^2+\Omega^2)>\sigma+.690 .$$
All direct and transformed terms are Schwartz as functions of the plane, uniformly per unit coefficient, by the Gaussian integral formulas. This also justifies Fourier transformation of the sums for any summable coefficients. For either finite group or pin the direct amplitude bound is 160 and transformed bound 400. The gain in transformed real rate over $\sigma$ is at least 1.10 except for the slow term whose gain is at least .690. These comparisons are in `product_tests`.

Here are explicit bounds for the linear maps between the two sets of equations.

* From one unit of tail to the head samples only transformed terms occur. The norm is at most $4000(1+13)\sum_{n\ge1} e^{-.061n}<9.2\cdot10^5$ since $\sigma+.690-\tau>.061$.
* From a direct head basis element to the tail jets, the value pair contributes only at its aliases, with coefficients $e^{-(h-\sigma)n}(1,\sigma-h)$, and the derivative pair analogously with $(0,1)$. The first group and origin start no earlier than 72 and the second group at 108. The geometric sums are bounded by $5.1\cdot10^{-20}$ per unit coefficient, using $e^{-.628\cdot72}, e^{-.439\cdot108}<3\cdot10^{-20}$. The direct slow product gives zero.
* Any transformed contribution with amplitude norm $M$ and gain $g$ costs at most
$$ M\,\frac{19}{.15}\frac{e^{-72g}}{1-e^{-g}} $$
in all the tail jets, since $1+13+\sigma+3<19$. With $M=400,g=1.10$ this keeps the total head-to-tail norm below $6\cdot10^{-20}$ for adjustable coefficients. With $M=4000,g=.690$ the tail-to-tail transformed norm is below $10^{-14}$. With $M=400,g=.690$ and total slow weight at most .2, the slow transformed cost is below $7\cdot10^{-18}$. Here $e^{-72\cdot.690}<3\cdot10^{-22}$ and $e^{-72\cdot1.10}<10^{-34}$.
* The direct target $W$ in the tail costs below $10^{-30}$, by the omitted-sample bound with $\sigma$ and the jet factors, starting at 72.

For clarity, the head-to-tail bound includes the first and second groups and the origin, while the slow term is counted separately. After solving the head exactly for any given tail $y$, the feedback to $y$ has norm at most
$$10^{-14}+6\cdot10^{-20}\cdot200\cdot9.2\cdot10^5<10^{-9}.$$
The constant term has norm at most $400\cdot6\cdot10^{-20}+7\cdot10^{-18}+10^{-30}$. The Neumann series therefore supplies exact contact data, with $\|y\|_1<4\cdot10^{-17}$ and total adjustable head change from the finite approximation below $10^{-8}$. All equalities at contacts in the proof are exact.

## 4. The large spatial half-line

Work with $e^{\sigma s}R$ and $e^{\sigma s}S$. In each, the direct slow term gives $+.054\,lP(s)$. Subtract it. The remainder still has vanishing value and derivative at each positive contact.

On $s\ge23$ choose a nearest contact $n$. The ratio $P(s)/(s-n)^2$ exceeds .05 and exceeds .68 on $[23,33.5]$. Indeed on each half gap the logarithm of this ratio is concave, using $(\log|\sin x|)''=-\csc^2x$ and $|\sin x|\le |x|$ on the removed factor. It suffices to check contact and gap-midpoint values in one period. On $[23,33.5]$ the requisite half gaps lie between 21 and 36, stopping at the midpoint of 31 and 36. These are the finite checks in `product_tests`.

For the weighted second derivative after removing the direct slow term, the per-unit bounds, summing magnitudes of the exponential amplitudes times the squared shifted rates, are
$$
\begin{array}{c|ccc}
s\ge &\text{first group}&\text{second group}&\text{transformed slow}\\\hline
23&63\cdot10^{-6}&4100\cdot10^{-6}&10\cdot10^{-6}\\
31&10^{-6}&121\cdot10^{-6}&10^{-6}.
\end{array}
$$
Each envelope decreases. The bounds use both direct and transformed terms per coefficient. Use total weights $400,1,.2$. The additional infinite tail costs at most $5000\cdot14^2\cdot4\cdot10^{-17}$, and $(e^{\sigma s} W)''$ costs below $10^{-12}$ on $s\ge23$ by (5) and $t\ge3.627$. The resulting bounds are below .031 and .001, respectively. Taylor's theorem from $n$ gives at most half that bound times $(s-n)^2$. For $23\le s\le33.5$ the whole segment to $n$ is above 23. For larger $s$ it lies above 31. In both regions the positive slow term dominates strictly off the contacts.

## 5. The compact spatial interval and the last parameter box

Here are the details of the exhaustive verification for $0\le s\le23$. The origin equalities used here follow from the differentiated Poisson identities in Part I, independently of any positivity test.

**Parameter boxes.** The interval $3.627\le t\le64$ is covered with subdivision as needed. Beyond 64 one box uses $a=-1$, $-10^{-30}\le d\le0$ in A, and $0\le a\le1/63$, $d=-1$ in B. In B, $0<c\le12te^{-t}$ and $1/t\le v\le1/(t-1)$ there. These bounds follow from §1, using $w\le40e^{-2t}$ for $t\ge64$. All scaled samples with $3\le n\le21$ have absolute value under $10^{-30}$ there by the exponential estimate in §2. Each initial box is split until the input and coefficient bounds pass. Finer subboxes need only the parent bounds. The zero in the upper endpoint field of the last box is a sentinel for infinity.

**Spatial calculation.** Write
$$ Z_0=e^{\sigma s}(U+TV),\qquad Z_1=e^{\sigma s}(V+TU),\qquad A(s)=e^{\sigma s}W(s). $$
The finite approximants to $Z_i$ depend linearly on the 20 inputs of §2. The two functions tested for positivity are $A-Z_0$ and $Z_1$. On each grid cell of width $1/16$ (audit $1/32$), `tables` encloses the Taylor coefficients of the finite functions through order 12. At the center these are real sums using the shifted rates $\sigma-z$ and powers divided by factorial. For derivative $j=0,1,2$ the following uniform radii are added, with $s_0$ the left edge of the current half cell:
$$
 \frac{400000\cdot 14^{13}}{32^{13-j}(13-j)!}
 +600\cdot10^{-8}\,14^j e^{-.43s_0}+10^{-8}.
$$
The first is the Taylor error by the finite amplitude bounds and half width at most $1/32$. The second follows from the adjustable coefficient error of §3 and the decay of both finite groups after weighting. The last covers the small infinite tail and compression of Taylor data. In detail the tail costs at most $5000(4\cdot10^{-17})14^j$. The code rounds components for the matrix product to a grid of $10^{-24}$ and verifies individual errors at most $10^{-22}$ with rounded sizes at most $10^7$. Each real dot product has at most 300 terms, hence error under $10^{-12}$. After input multiplication with sum norm 40, and evaluating the polynomial or its first two derivatives at absolute offset at most $1/32$, this contributes below $2\cdot10^{-10}$ by the differentiated geometric series.

**Positive boxes.** For the two strips of width $1/32$ adjoining each positive node, each subbox proves positive second derivative, except for the analytic estimate at 1 below. In the zero-at-origin case the first subinterval can use the positive first derivative. Elsewhere `good` proves a positive lower bound by direct intervals, by a first derivative bound for $Z_1$, or by the value and slope at the midpoint together with a second derivative enclosure for $A-Z_0$. The quadratic remainder uses $[0,\text{radius}^2]/2$. The checks are permitted to subdivide in either variable. Both children must pass and failure at the depth limit raises an exception. Thus a printed pass is a cover of intervals including endpoints.

Close to $n=1,3,4$ we often subtract the common affine jet at $n$ before evaluating at the subinterval midpoint. Here is the identity implemented by `subtract`. If $y=s-n$, $z=t-\sigma$, $A_0=A(n)$, $G=A'(n)$ and $I_j(v)=\int_0^1 u^j e^{-vu}du$, then
$$
 A(s)=(A_0+(G+z A_0)y)e^{-zy},\qquad
 A(s)-A_0-Gy=-y^2 z(A_0 z I_1(zy)+G I_0(zy)).
$$
The derivative of the remainder is $-yz(G I_0(zy)+(G+zA_0)e^{-zy})$. Both moments decrease with the argument and have elementary endpoint formulas with the limits $1,1/2$ at zero. `shifted_rows` subtracts exactly the corresponding linear combinations of the two input columns from the Taylor evaluation for $Z_0$, using the same scaling. This centering improves enclosure widths. It makes no approximate contact assumption.

**Analytic estimates at 1.** For $t\ge24$, $|y|=|s-1|\le1/32$, the code proves $Z_0''<30$. We show $A(s)-A(1)-A'(1)y>15 y^2$ for $y\ne0$. With $z=t-\sigma>22$, the quotient by $e^\sigma y^2$ in A is $z^2 I_1(zy)+(\sigma-d) z I_0(zy)$. Already the first term exceeds 100, by writing it as $\int_0^z v e^{-yv}dv$ and restricting to $[0,22]$. In B put $g=1-\sigma a$. The quotient is
$$ z\left[g(I_0-I_1)-v I_1\right]. $$
Here $g\ge 1-1.069/23$. For $y\ge0$ one has $I_1\le I_0-I_1$ by reflection. For $y<0$ one has $I_1\le(1+z|y|)(I_0-I_1)$ by expanding $e^{z|y|u}$ in nonnegative powers and integrating. Since $v\le1/(t-1)$ the quotient is at least $.87 z(I_0-I_1)$. The latter product without $.87$ equals $\int_0^z(1-r/z)e^{-yr}dr$, bounded below by $11-22^2/(6\cdot32)$ by truncation at 22 and $e^{-r/32}\ge1-r/32$. Including $e^\sigma$ gives the required margin. Contact makes this sufficient.

**Other last-box estimates.** In A, holding $d$ fixed, $(-1+(d-t)y)e^{-ty}$ increases with $t$ for $y=s-1$, since the derivative is $(t-d)y^2e^{-ty}$. Use $t=64$ for a lower bound. For B, use zero at $s\ge1$ as a lower bound, and $s e^{64(1-s)+\sigma s}/64$ on $1/2\le s\le31/32$ by monotonicity of $e^{t(1-s)}/t$. In B on $0\le s\le1/2$ the code checks $Z_0'<10^8$. The difference $A(s)-A(0)$ is at least
$$ v s (e^{t/2}-ct e^t)>10^8s $$
by $1-e^{-x}\le x$ and the bounds on $v,c$. On positive contact strips with $n\ge3$ the lower bound on $A''$ is zero for B and $-10^{-40}$ for A. Indeed with $s\ge3-1/32$ the absolute value in A is bounded by $5t^3s\exp(-t(s-1)+\sigma s)$. The maximum of this bound in the stated range occurs at $t=64,s=95/32$, and is below $10^{-40}$. In B the second derivative has the sign of $(t-\sigma)(s+c)-2$.

**Integer implementation.** The endpoints in `I` are multiples of $10^{-55}$ (audit $10^{-60}$). Operations use outward integer division. The value of $\pi$ is enclosed by Machin's formula with alternating arctangent series. Exponentials of real or complex intervals reduce the sum norm to at most $1/8$, use the degree-36 series with error at most $2(1/8)^{37}/37!$ in each component and square back. The trigonometric factors use the same complex exponential. The Fourier convention and the multiplication of conjugate terms are implemented in `coeff`, `frequency` and `system`. Displayed floating point decimals are for reading only. The interval checks compare integers.

