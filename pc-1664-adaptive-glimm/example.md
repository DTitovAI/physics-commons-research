# Every interval can be rough at every common scale

Here is an explicit continuous periodic datum for [the theorem](proof.md) with $\beta=1/4$. It can be made arbitrarily small. On every bounded nonempty open interval $J$ it satisfies, for all sufficiently large $N$,
$$
 \inf_{\operatorname{TV}_J b\le N}\|f-b\|_{L^1(J)}
       \ \ge\ \frac{c_J}{\log_2 N}.                                      \tag{6}
$$
Thus no global choice of a subsequence of approximation scales on any one interval accounts for this example.

## Alternating supports at a common location

Put $K_0=16$, $K_{j+1}=2^{K_j}$. Use one-periodic continuous trapezoids $\chi_0,\chi_1$ bounded between zero and one. The first vanishes outside $[0,3/8]$ modulo one, equals one on $[1/8,1/4]$ and is linear on the two remaining ramps. Translate it by $1/2$ to get the second. Use a one-periodic triangular wave $w$ taking values $1,-1,1$ at $0,1/2,1$ and linear in between. It has mean zero, mean square $1/3$ and Lipschitz constant four. For $n=2j+i$, $j\ge1$, $i=0,1$, put
$$
 p_n(x)=\chi_i(jx)\,w(K_n x),\qquad
 f(x)=d+\lambda e\sum_{n\ge2}\frac{p_n(x)}{K_{n-2}}
$$
with a unit state vector $e$ and a sufficiently small fixed $\lambda>0$. The sum converges uniformly. In particular $\|f-d\|_\infty\le 2\lambda/K_0$.

For any point $x$ and pair $2j,2j+1$ one member $n$ vanishes on $B(x,1/(20j))$ since the supports have separation $1/(8j)$. At $r_n=K_{n-1}^{-2}$ that member is absent. The lower terms together have Lipschitz constant $\le C\lambda K_{n-1}$ by geometric growth. The higher tail is bounded by $2\lambda/K_{n-1}$. Comparing with a constant on this ball gives
$$
 E_f(x,r_n)\le C\lambda K_{n-1}^{-1}=C\lambda\sqrt{r_n}.
$$
Thus (2) holds **everywhere**, with no exceptional set. This smallness is available at one of two radii per pair.

## Obstruction to a common scale

Take a bounded interval $J$. For large $n=2j+i$, the flat tops of $\chi_i(jx)$ inside $J$ contain a union $U$ of whole periods of $w(K_n x)$ with $|U|\ge |J|/16$. Indeed, whole mask periods lose at most $2/j$ in total length before taking the one-eighth flat fraction; then rounding the flat pieces inward loses at most $2(j|J|+2)/K_n$. The test $\phi=\mathbf1_U w(K_n x)$ has absolute value at most one. For any scalar BV function $b$,
$$
 \left|\int_J b\phi\right|\le \operatorname{TV}_J b/K_n .
$$
Subtract a constant on each whole period and sum the oscillation bounds. The test sees the $n$th mode with integral $|U|/3$. For the projection on $e$ of any BV approximant with variation at most $N$, it follows that
$$
 \|f-b\|_{L^1(J)}
 \ge \frac{\lambda |J|}{48 K_{n-2}}
 -\frac{N+C_J\lambda K_{n-1}}{K_n}
 -\frac{2\lambda |J|}{K_{n-1}}.                                         \tag{7}
$$
Choose the first $n\ge2$ with $K_n\ge N^2$. Then $K_{n-2}=\log_2 K_{n-1}<2\log_2 N$ for $N$ large. The two subtracted terms are $o(1/K_{n-2})$, since $N\le\sqrt{K_n}$ and $K_{n-1}=2^{K_{n-2}}$. This proves (6).

In particular there is no positive local fractional Sobolev regularity anywhere. Indeed for $0<s<1$, membership in $W^{s,p}$ on a slightly larger interval implies cell-average approximation on mesh $\ell$ with $L^1$ error $O(\ell^s)$ on $J$. Apply Jensen on each cell and use $|x-y|\le\ell$ in the fractional seminorm, then Hölder on the bounded union. For $p=\infty$ use the Hölder bound. The approximant has variation $O(1/\ell)$ by boundedness. Higher orders imply the same conclusion with a smaller exponent. The contradiction with (6) excludes every such space and also finite variation. Moreover the Glimm–Lax estimate on any positive time slice gives variation $O_J(1/t)$, so **every** solution with this trace approaches it in $L^1(J)$ no faster than a constant times $1/\log(1/t)$. In particular the algebraic initial-convergence hypothesis in CFK Proposition 2.2 fails even on subsequences. Nor can a solution have variation bounded by $C_J t^{-1+\eta}$ for all sufficiently small times on a fixed interval, for any $\eta>0$. Indeed on any smaller interval the equation bounds its time increments in $L^1$ by the time integral of the spatial variation times a local Lipschitz constant of the flux. Test first against a compactly supported spatial function bounded by one and then take the supremum. Integrating from zero using the initial trace would give the impossible rate $O(t^\eta)$.

## A modulus independent of the perturbing datum's regularity

For a fixed observation interval use the half-ball cover of the proof with one of the two radii at each centre. A minimal finite cover has bounded overlap. Cauchy–Schwarz for the perturbation terms can be used separately for the two radii, since for either one the full balls at most quadruple the overlap. For $\delta=\|h-f\|_{L^1(I+[-1,1])}$ and the same small uniform amplitude cap, this gives
$$
 \sup_{t\le T}\|u(t)-v(t)\|_{L^1([-R,R])}
 \le C_{R,T}\left(K_{2j-1}^{-1/2}+K_{2j}^{1/2}\sqrt\delta\right)
 \quad(j\ge1).                                                         \tag{8}
$$
Indeed $\sum r$ stays bounded, the largest $r^{1/4}$ is $K_{2j-1}^{-1/2}$, and the largest $r^{-1/4}$ is $K_{2j}^{1/2}$. For equal radii the centres of half-balls covering a given point with the full balls lie in an interval of length $2r$; their half-balls are contained in an interval of length $3r$ with overlap at most two, so there are at most six. This proves the overlap assertion with a harmless constant. Taking the infimum in (8) gives an explicit modulus tending to zero. No Hölder dependence is asserted for this example.

## Arbitrarily slow prescribed rates

More generally let $\omega(N)>0$ decrease to zero. In the recurrence choose integers
$$
 K_{m+1}\ge2^{K_m},\qquad
 \omega(\sqrt{K_{m+1}})\le K_m^{-2}.
$$
The two-radius proof and (7) remain valid. Minimality of $n$ implies $N>\sqrt{K_{n-1}}$, so $\omega(N)\le K_{n-2}^{-2}$. It follows that the best variation-$N$ error divided by $\omega(N)$ tends to infinity on every $J$. By using $\max(\omega(N),1/\log_2(2+N))$ in the construction one retains (6). This assertion is about approximation of the trace and the rate of attainment of that trace. It does not lower-bound the distance between two solutions with different data.
