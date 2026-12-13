# A cube-root obstruction and algebraic upper bounds from a single entropy

**PC-1657. Denis Titov, Independent researcher. Partial result.**

## 1. Scope and conclusions

Use the [public statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1657) and denote the weak residual on a strip by $R_{g,h}$. Its signs are initial minus final plus the integral of $g\phi_t+h\phi_x$. The hypotheses are a uniform small spatial BV bound, fixed support $[-R,R]$, initial error at most $\varepsilon$ in $L^1$, time modulus $M|t-s|+\varepsilon$ in $L^1$, and on every strip

$$
 |R_{{\rm id},f}|\le\varepsilon(t-s+\varepsilon)\|\phi\|_{W^{1,\infty}},
 \qquad
 R_{\eta,q}\ge-\varepsilon(t-s+\varepsilon)\|\phi\|_{W^{1,\infty}}
 \quad(\phi\ge0\text{ for the second bound}).
$$

Use measurable approximations, the usual small-BV semigroup range for $u_0$, smooth fluxes and entropies, and positive definite entropy Hessian on a compact state neighborhood. Write $E_*=\sup_{0\le t\le T}\|v(t)-S_tu_0\|_1$.

* **Obstruction.** Already on Kaiwen Jin's fixed genuinely nonlinear two-field system, no proposed $o(\varepsilon^{1/3})$ bound works, even allowing a constant depending on the initial datum. For each proposed modulus there is **one fixed datum** defeating it along a sequence. A single explicit datum defeats all powers greater than $1/3$.
* **Exact subclass order.** For finite trains of disjoint positive translating rectangular weak Burgers pulses, arbitrary heights and widths, the worst error over data is of order $\varepsilon^{1/3}$. The entropy solutions need not be disjoint. No distributional positive-part bound on the entropy production is assumed.
* **Universal scalar upper bound.** For every uniformly convex scalar flux and one uniformly convex entropy, the full approximation class satisfies $E_*\le C\varepsilon^{1/5}\sqrt{1+|\log\varepsilon|}$. Reflection covers a concave flux. The proof is in [the backward fan argument](fan.md).
* **Coupled upper bound.** For an arbitrarily large finite system with a nonlinear density and distinct transported contacts coupled through that density, one total entropy suffices for $E_*\le C\varepsilon^{1/10}\sqrt{1+|\log\varepsilon|}$. This includes nonlinear fluxes in the original conserved coordinates. See [mass coordinates](transport.md).

These bounds do not identify the optimal exponent for all scalar flows, or prove an algebraic upper bound for general coupled genuinely nonlinear systems. See [comparison and sources](sources.md).

## 2. Pulse input and priority

Use exactly the two-component system and pulse mechanism of [Kaiwen Jin, Theorem 1.1 and Lemma 2.1](https://raw.githubusercontent.com/MColbrook/AIM/main/research/solutions/367-hyperbolic-error-counterexample/paper/paper.pdf). Jin obtained the error power $3/7$ for one fixed datum and disproved the earlier square-root logarithmic proposal. The new issue here is how far the obstruction can go and whether it has a converse. On $(-1,1)^2$ use

$$
 f(u,z)=(u^2/2,2z+z^2/2),\quad
 \eta=(u^2+z^2)/2,\qquad q=u^3/3+z^2+z^3/3 .
$$

The eigenvalues $u,2+z$ are separated and both fields genuinely nonlinear. Set $z=0$. Take a pulse of height $a>0$, width $w>0$, initial left end $l$, and translate it at $a/2$. This is an exact weak solution. Its entropy residual is

$$
 \frac{a^3}{12}\int_s^t[\phi(r,l+w+ar/2)-\phi(r,l+ar/2)]\,dr.              \tag{1}
$$

The jumps have opposite entropy defects. Thus the negative residual costs at most $a^3w/12$ times $(t-s)\|\phi_x\|_\infty$. The true entropy solution has a fan from $l$ with value $(x-l)/t$ up to $l+at$ and the same right shock until the fan reaches it at $2w/a$. Integrating the two triangles on the fan gives $L^1$ distance $a^2t/4$ up to that time. On this interval either profile has variation $2a$, mass $aw$ and time Lipschitz constant at most $a^2$ in $L^1$ (fan and right shock each contribute $a^2/2$ for the entropy profile).

## 3. The sharp train bound

First consider just the translating profiles in a finite train whose intervals have strictly positive gaps throughout $[0,T]$. Put $A=\sum a_i$ and $B=\sum a_i^3 w_i$. Then $2A\le\delta$ for the variation budget $\delta$. Take a nonnegative compact test equal to $R+2-x$ throughout $[0,T]\times[-R,R]$. Its norm can be bounded in terms of $R,T$. By (1) on $[0,T]$, the entropy hypothesis forces $TB/12\le C\varepsilon(T+\varepsilon)$. In particular $B\le C\varepsilon$. A single test detects the entire train.

Remove all pulses with $w_i<a_i$. At either endpoint the deleted mass is $\sum_{\rm thin}a_iw_i$, and the entropy semigroup is $L^1$ contractive. For the retained train break the evolution into sufficiently short steps so the separate Riemann problems of each step do not interact. This is possible by the finite positive minimum gap, width and bounded speeds. By the two-triangle calculation the local error from the current translating data is $\sum_{\rm retained}a_i^2/4$ times the step. Sum using contraction. Consequently

$$
 E_*\le \varepsilon+2\sum_{\rm thin}a_i w_i+
           (T/4)\sum_{\rm retained}a_i^2
 \le \varepsilon+C_T\sum_i (a_i^3w_i)^{1/3}a_i^{2/3}
 \le \varepsilon+C_T B^{1/3}A^{2/3}.
$$

Here the first step allows the prescribed initial error. In the product system use the sum of scalar $L^1$ norms and a fixed norm-equivalence factor on the initial error. The width comparison uses $w_i^2\le a_i^2$ for thin pulses and $a_i\le w_i$ for the rest. The last step is Hölder. No lower bound on the smallest gap occurs in the answer.

For a matching lower bound take $T=R=M=1$ and a small fixed $m>0$, $2m<\min(1,\delta)$. Put $N$ pulses at left endpoints $2ia$, $0\le i<N$, with width and height $a=m/N$. Their fans and shocks do not interact on the unit interval. Take the exact initial profile. Then

$$
 \varepsilon_N=Na^4/12,\qquad
 E_* = Na^2/4,\qquad E_*^3=(3/16)m^2\varepsilon_N.              \tag{2}
$$

The time Lipschitz constant is at most $Na^2<1$. By monotonicity of the tolerance and the bounded ratios $\varepsilon_N/\varepsilon_{N+1}$ this gives the lower order for every sufficiently small tolerance over varying data.

## 4. Fixed initial data

Use masses of amplitude $m_j=\kappa/j^2$, with $2\sum_j m_j<\min(1,\delta)$, and disjoint consecutive blocks of lengths $2m_j$. Use the preceding $N_j$-pulse construction in block $j$ with $a_j=m_j/N_j$. Let $u_0$ contain all the blocks. At trial $j$ translate just that block, using the exact entropy profiles of every other block. On the unit interval all profiles fit in their own cells of length $2a_i$. The variation and support bounds hold, and the time Lipschitz constant is at most $\sum_i m_i a_i<1$. All residuals pass from finite truncations by uniform $L^1$ convergence, since the summed masses of omitted blocks tend to zero. The same truncation and contraction identify the entropy trajectory. The other blocks contribute only nonnegative entropy residuals. Hence

$$
 \varepsilon_j=m_j^4/(12N_j^3),\qquad
 E_j=m_j^2/(4N_j),\qquad
 E_j/\varepsilon_j^{1/3}=(3/16)^{1/3}m_j^{2/3}.
$$

For any positive proposed $\omega(r)=o(r^{1/3})$, choose $N_j$ successively to make $\varepsilon_j$ decrease to zero and $\omega(\varepsilon_j)/\varepsilon_j^{1/3}\le m_j^{2/3}/j$. This fixes one $u_0$ once and for all and makes the error-to-modulus ratio unbounded. In particular $N_j=2^{j^2}$ gives one datum defeating all powers strictly greater than $1/3$, even with any fixed logarithmic multiplier. This construction does not assert a nonvanishing cube-root ratio along that one datum.
