# A prime-grid bound at both ends of a fastest beam loading

**Partial result for [PC-91443](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91443).** Let $\mu$ attain the shortest duration $T_*$ with all positive square moments zero, and put
$$
 m(s)=\min\{\mu([0,s]),\,\mu([T_*-s,T_*])\}.
$$
If the absolutely continuous part of $\mu$ has positive mass, then
$$
 \boxed{\displaystyle
   \sum_{\ell\ge 2}\frac1\ell
   \left(\frac{2^{-\ell/4}}{m(4^{-\ell})}\right)^4<\infty .} \tag{1}
$$
In particular $m(s)\gg s^{1/8}(\log(1/s))^{-1/4}$ at every sufficiently small scale. Even $m(s)=O(s^{1/8})$ at all small scales is impossible. This excludes any optimum given by a weak-$L^{8/7}$ rate. More generally, the test uses total mass including any singular part. It does not exclude every mixture.

The [proposal note by Xinglang Zhang and Zhiqing Cui, §§2–5](https://github.com/DelicateNorman/monotone-beam-loading/blob/730ea7e88f43fccd3221e9d324a0f1abb8f16986/proof.pdf) gives $m(s)\gg_\epsilon s^{1/4+\epsilon}$ under the same hypothesis, excluding $L^p$ rates for $p>4/3$. I use their separator, their five-point interpolation idea and their one-sided argument. I strengthen the smoothing estimate via positive quadratic forms, arithmetic sampling and an adaptive choice of primes. Prime grids and quadratic characters also occur in a different setting in [Fan–Lott, §9](https://arxiv.org/abs/2610.07765v3), who consider polynomials nonnegative on the entire circle. The separator here has mean zero and changes sign.

## 1. Reduction to an estimate on an arc

Use normalized circle measure $dt/(2\pi)$ and coefficients with $e^{-ikt}$. The specific inputs from the proposal note are $6\pi/5<T_*<2\pi$ and a real $D\in L^1$ supported **in frequency** on $\{\pm n^2:n\ge1\}$, strictly positive almost everywhere on $(0,T_*)$. Their construction takes a weak limit of normalized separators on shorter intervals, uses the five samples to prevent loss of mass, then applies the signed-square uniqueness lemma. No integration of the unsmoothed representative against a singular measure will be needed.

Fix a smooth nonnegative kernel of ordinary integral one supported inside $(0,1)$. Let $D_s$ be either one-sided average of $D$ at width $s$, that is, the ordinary kernel integral of $D(x\pm su)$ in $u$. Its coefficients at $\pm n^2$ are the corresponding coefficients of $D$ times factors bounded by $C_B(1+sn^2)^{-B}$ for each fixed $B$. It is nonnegative a distance $s$ inside the arc, and continuous everywhere.

For either choice we will prove
$$
 \sum_{\ell\ge 2}\frac1\ell
       \left(\frac{\|D_{4^{-\ell}}\|_\infty}{2^{\ell/4}}\right)^4<\infty ,
 \qquad \|D_{4^{-\ell}}\|_\infty\ll 2^{\ell/4}\ell^{1/4}. \tag{2}
$$

## 2. Square summability after removing large coefficients

Put $c_n=\widehat D(n^2)$. We use the elementary bound
$$
 \sum_{n\le R}|c_n|^2\ll_\epsilon R^\epsilon \quad(\epsilon>0). \tag{3}
$$
Indeed smooth with the Fejér kernel of order larger than $2R^2$ and at most $4R^2+2$. Its $L^1$ cost is bounded. For the resulting polynomial $P$, expand $\|P\|_4^4$ by Parseval on $|P|^2$. Every nonzero difference occurs $O_\epsilon(R^\epsilon)$ times by the divisor bounds for differences and sums of two squares (factorization and the classical two-squares formula). Cauchy–Schwarz gives $\|P\|_4^4\ll_\epsilon R^\epsilon\|P\|_2^4$, including the zero term separately. Interpolation $\|P\|_2^3\le\|P\|_1\|P\|_4^2$ proves (3), since the relevant Fejér multipliers are bounded below by $1/2$.

Choose a smooth $w\ge0$ supported compactly in the open arc, equal to one on a closed interval of length $>6\pi/5$. Put $f=wD\ge0$. Split the coefficients at
$$
 I=\{n:|c_n|\le n^{-1/8}\}.
$$
We claim
$$
       \sum_{n\in I}|c_n|^2<\infty,\qquad
       \sum_{n\le R,\ n\notin I}|c_n|\ll R^{1/4}. \tag{4}
$$
The second assertion follows from (3) with $\epsilon=1/8$. For the first, use any finite $A\subset I$ and $g=\sum_{n\in A}c_ne^{in^2x}$, $S=\sum_{n\in A}|c_n|^2$. Since the gaps between positive squares grow linearly, $\widehat f(n^2)=\widehat w(0)c_n+O_B(n^{-B})$ for every $B$, using rapid decay and bounded coefficients. Therefore
$$
 |\widehat w(0) S+O(1)|^2=\left|\int f\overline g\right|^2
                 \le \widehat f(0)\int f |g|^2.
$$
We show the last integral is $O(1+S)$. The diagonal costs $\widehat f(0)S$. For $m>n$ in $A$, expand $\widehat f(m^2-n^2)$. Negative square frequencies give an absolutely bounded total by rapid decay at $m^2-n^2+k^2\ge m+k^2$, $k\ge1$.

For positive squares, group by $R\le m<2R$ dyadically and $a=m^2-n^2-k^2$. The part $|a|>R/2$ is summable over $R$ by decay of $\widehat w(a)$, using at most $4R^2$ choices of $(m,n)$ per $a$ and at most one $k\ge1$ per pair. For the remaining shifts $k\le 3R$. If $n^2+a=0$ then $k=m$ and the total over all such triples is bounded by
$$ S\sum_{n\ge1}|c_n|\,|\widehat w(-n^2)|.$$
The exception $k^2+a=0$ would require $m=n$.

For each other fixed shift, a given $n$ allows $O_\epsilon(R^\epsilon)$ pairs $(m,k)$ from $m^2-k^2=n^2+a\ne0$, and a given $k$ has the same bound with $n$ interchanged. Cauchy–Schwarz and (3), with smaller exponents there, give
$$
    \sum_{\text{these triples}} |c_m c_n c_k|
        \ll_\epsilon R^{-1/8+\epsilon}
$$
using $m\in I$. Sum with $|\widehat w(a)|$, then sum over dyadic $R$. This proves the integral estimate, bounding $S$ independently of $A$ and proving (4). This step needs only local positivity.

## 3. A grid test using both signs of the square frequencies

Write $H=D_s$, and $A_p h(x)=p^{-1}\sum_{j=0}^{p-1}h(x+2\pi j/p)$. For primes $p\equiv1\bmod4$, let $\chi$ denote the quadratic character, zero at zero. The grid average weighted by $\chi(j)$ has multiplier $\tau_p\,\chi(k)/p$ at $k$, where $\tau_p=\sum_j\chi(j)e^{2\pi ij/p}$ has absolute value $\sqrt p$. This follows by substitution for nonzero residues and finite Parseval, since each of the $p-1$ nonzero transforms has the same modulus. At either sign of $n^2$ the character is one unless $p\mid n$, in which case the ordinary grid mean recovers the term. Hence
$$
          |H(x)|\le(1+\sqrt p)A_p|H|(x). \tag{5}
$$
The use of $p\equiv1\bmod4$ ensures the **same** multiplier on both signs.

For sufficiently small $s$, $wH\ge0$. The five samples at increments $2\pi/5$ are a combination of the constant and first harmonics on the five-point group. Any three determine all five, by quadratic interpolation, with a uniform constant since there are finitely many choices. At least three fall where $w=1$. Thus
$$
 |H(t)|\le C\sum_{j=0}^4 (wH)(t+2\pi j/5).
$$
Average (5) over $\mathcal P=\{p\equiv1\bmod4:P\le p\le2P\}$. It suffices to bound the supremum in $x$ of the **average** of $A_p(wH)(x)$, since the five shifts are independent of $p$. In particular, the absolute values may be removed before expanding in Fourier coefficients.

## 4. Counting aliases at the scale where they occur

Set $s=4^{-\ell}$, $N=2^\ell$ and $N^{3/8}\le P\le N^{5/8}$. The prime number theorem in the fixed progression $1\bmod4$ gives $|\mathcal P|\asymp P/\ell$ for large $\ell$. Write $h(k)$ for the number of primes in $\mathcal P$ dividing a nonzero integer $k$, with the convention $h(0)=0$. The zero Fourier mode in the mean is separately $O(1)$ by the $L^1$ bound. The other modes cost at most a constant times
$$
 \frac1{|\mathcal P|}\sum_{\pm}\sum_{a\in\mathbb Z}|\widehat w(a)|
 \sum_{n\ge1}|c_n|(1+n^2/N^2)^{-2}\ h(\pm n^2+a). \tag{6}
$$
This uses absolute convergence at each fixed $s$.

In a block $L=2^j\le n<2L$, $j\ge0$, put $U=1+j/\ell+\log(2+|a|)$. Then
$$
      \max h(\pm n^2+a)\ll U,\qquad
      \sum_{L\le n<2L} h(\pm n^2+a)^2
                 \ll U\,|\mathcal P|(L/P+1).
$$
The first follows by multiplying the distinct prime divisors. For the second, each prime has at most two roots of the shifted square congruence, and $h^2\le(\max h)h$.

For $n\notin I$, (4), the maximum bound and the decay in (6) cost $O(N^{1/4}\ell/P)=O(1)$ after summing the geometric tails and the shifts. For $n\in I$ let $b_j$ be their coefficient $\ell^2$ norm in the block. Cauchy–Schwarz using the second estimate and summation in $a$ bound this part by
$$
 C\sum_{j\ge0} b_j(1+2^{2(j-\ell)})^{-2}
 (1+j/\ell)^{1/2}
 \left(\frac{\sqrt{2^j\ell}}{P}+\sqrt{\frac{\ell}{P}}\right).
$$
The second term costs $O(\ell/\sqrt P)$ since $\sum b_j^2<\infty$ and the squared weights sum to $O(\ell)$. The first costs at most $C\sqrt{N\ell}\,E_\ell/P$, where
$$
 E_\ell=\sum_{j\ge0}2^{-|j-\ell|/2}b_j,\qquad
 \sum_\ell E_\ell^2<\infty
$$
by convolution with a summable sequence. We obtain
$$
 \|H\|_\infty\ll \sqrt P\,\big(1+\sqrt{N\ell}\,E_\ell/P\big).
$$
Now choose $P=\sqrt N\,\max\{\ell^{-1},\sqrt\ell\, E_\ell\}$. This lies in the allowed window for large $\ell$ since $E_\ell$ is bounded. Consequently
$$
 \frac{\|H\|_\infty^4}{N\ell}\ll \ell^{-3}+E_\ell^2 .
$$
This proves both estimates in (2).

## 5. Returning to the measure

For either orientation $\int D_s\,d\mu=0$ by the vanishing square moments. For the right-looking kernel the integrand is nonnegative on $[0,T_*-s]$. On a fixed compact subinterval carrying positive absolutely continuous mass, Fatou's lemma on that part alone and the positivity of $D$ almost everywhere give a strictly positive lower limit. Hence $\mu([T_*-s,T_*])\|D_s\|_\infty$ is bounded below by a positive constant for all small $s$. The other kernel gives this conclusion at zero. Taking the larger of the two norms in (2) proves (1), and monotonicity between consecutive scales gives the stated pointwise estimate.

If either endpoint mass is $O(s^{1/8})$ then (1) dominates a harmonic series. Even $O(s^{1/8}(\log\log(1/s))^{1/4})$ at one end is impossible. For a nonnegative weak-$L^{8/7}$ density, integrating its decreasing rearrangement up to $s$ gives $O(s^{1/8})$, proving the exclusion.

There is still a gap. For example, a mass profile of order $s^{1/10}$ passes (1). This observation gives no feasible example. A further argument is needed to rule out such concentrations using the square moments and the optimal support together, or to construct a mixed optimum.
