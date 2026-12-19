# Active components at the dipole threshold and on the open square

Denis Titov · Independent researcher · [PC-3064](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3064)

## 1. Result and scope

Take fixed integer $q=d-1\ge1,\ k\ge3$, all the block moves in the question, and nonempty centered sectors. The dimension of a component is its number of words, $D_{\max}$ includes singletons in taking the maximum, and active means dimension greater than one. In the chain fix $0<\nu<q$ with $N=\nu L+O(1)$ and $X/(NL)\to1/2$. Put $u=\min(\nu,q-\nu)$ and $u_c=1/(k-2)$.

| Chain | Limit of $D_{\max}/D$ | Input |
|---|---|---|
| $u<u_c$ | 0, exponentially | [Entropy proof](chain.md), strict phase known previously |
| $u=u_c$ | 0 | [Integer invariant and fluctuation proof](chain.md) |
| $u>u_c$ | 1 | [Han's open-window theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/463) |

The open-window result used here is the theorem weakFragmentationAboveCritical at the end of [the supplied Lean source](https://github.com/youn34756-ship-it/PC-003768/blob/a9f408e2a8a7cd560e0acbfbacd84e4017a13919/submission/Solution.lean). Its definitions at the beginning use the same sector, contiguous intervals of width at most $k$, the largest reachability class, and the same centering limit. Its two strict inequalities are exactly $u>u_c$. This row is cited, not claimed as a new proof or a local formal check. The map $n_i\mapsto q-n_i$ preserves adjacency, and the transformed first moment is $qL(L-1)/2-X$, centered for the hole density.

Thus a nonempty weak interval occurs precisely for $q>2/(k-2)$. Each end itself is strong. The strong side includes the touching case. On the **open square**, for any limiting filling $0<\nu<q$ and $X/(NL)\to(1/2,1/2)$,
$$
 D_{\max}\sim D\sim
 \frac{12\exp S_L}{(2\pi)^{3/2}\sigma^3 L^5}.
$$
Here $S_L$ is the sum of the tilted one-site entropies matching all three totals exactly and $\sigma^2$ is the untilted-in-space one-site variance at density $\nu$, defined in [probability.md](probability.md). The proof is [growth by layers](square.md) from a [finite seed](seed.md), with the finite claims reproducible by [tiles.py](tiles.py). No conjecture about the existence of a thermal region is assumed. At exactly full filling (or the empty configuration) in either geometry $D=D_{\max}=1$, with no active component.

**Qualification about “fixed”.** The two strict chain rows hold under convergence of density alone. The critical proof includes $N/L\to u_c$ with $N\le u_c L+O(1)$ and the reflected high-density case. If $q>2u_c$ and only a limiting critical density is specified, there is no universal answer. For each sufficiently large $j$ take density $u_c+1/j$ and choose a successively larger length with rounded charge and nearest central admissible moment at which the fraction exceeds $1-1/j$ by the open-window theorem. These sectors approach the threshold with fraction tending to one. Rounding the critical density itself gives zero in the limit. Interleaving prevents convergence. We do not supply a crossover function on the weak side.

## 2. An exact finite algebraic characterization in either dimension

This part is independent of the asymptotic arguments. At every site $i$ use two variables $P_i,Q_i$. For a subarray on $B$ write
$$
 m_B(a)=\prod_{i\in B}P_i^{a_i}Q_i^{q-a_i}.
$$
Over $\mathbb Q$ generate an ideal by every difference $m_B(a)-m_B(a')$ on an allowed window $B$ with matching local charge and first moments. Use the full windows or all allowed supports. Fix any monomial order. Reduce via a binomial Gröbner basis. For a whole word $a$ let $C(a)$ be the normal form of its whole monomial.

Two words at fixed totals are connected **if and only if** $C(a)=C(a')$. In fact the ideal is homogeneous for the separate site degrees $\deg P_i=\deg Q_i=e_i$. At multidegree $(q,\ldots,q)$ every generator can only be multiplied by monomials using sites outside its window, each at degree $q$. This piece is exactly the span of graph-edge differences. The quotient basis is indexed by components, since edge differences telescope along paths and coefficient sums on components annihilate them. The binomial algorithm produces only differences or zero under S-polynomials and reduction, and no monomial can be in the ideal by evaluation at all ones. Thus every reduced word is a single coefficient-one monomial.

Take the coefficient of $z^N t^X$ in
$$
 \prod_{i}\left(\sum_{a=0}^q z^a t^{ia}P_i^aQ_i^{q-a}\right),
$$
with multi-index notation for square moments. Reduce in $P,Q$. Every surviving monomial labels one component and its coefficient is the dimension. The maximum coefficient is $D_{\max}$, and coefficients above one give exactly the active list. This is an algebraic characterization without a polynomial cost claim. A word is active precisely if at least one window has an alternative filling with identical local totals.

## 3. Leading exponential size on the chain, even on the strong side

For each finite chain length $s$ and component $C$ take the point
$$
 (\rho_C,h_C)=(N_C/s,\log|C|/s).
$$
Use all moments, not just centered ones. Let $\Phi(\nu)$ be the supremum of $\sum w_C h_C$ over finite convex combinations at $\sum w_C\rho_C=\nu$. This is an explicit variational expression in the finite coefficients of Section 2. It includes the endpoints $(0,0),(q,0)$, is concave and bounded between zero and $\log(q+1)$, hence continuous on the interior. For all centered sequences of interior limiting filling,
$$
 \log D_{\max}=L\Phi(\nu)+o(L).
$$
The upper bound follows by taking the single point associated to the current maximizing component. For the lower bound fix a finite combination and $0<\delta<1$. Put $\lfloor (1-\delta)Lw_C/(2s_C)\rfloor$ copies of each block on the left and their reflected blocks on the right, mirrored about the chain center. Use independent choices within each block and its reflection. Since the block moments are fixed, each pair is centered regardless of the independent choices. The remaining middle interval has length $m=\delta L+O(1)$ and needs $\nu m+o(L)$ particles with moment deviation $o(L^2)$ from its own center. This is feasible for large $L$. Packing to either end gives extrema separated from the center by $(\nu(q-\nu)/(2q)+o(1))m^2$, and successive unit hops from left packing to right packing attain all intervening integer moments. Those hops prove existence only. Fix any one such middle filling. Moves within the outer blocks now exhibit a connected subset of size at least $\exp((1-\delta)L\sum w_C h_C-O(1))$. Take the supremum and let $\delta$ decrease to zero.

Thus $\Phi<H$ strictly in the low and reflected high phases. If the weak interval is nonempty, $\Phi=H$ throughout its closure by continuity and the counting formula. In particular the vanishing fraction at either endpoint there is subexponential. If $q=1,k=3$ every chain word is frozen by direct inspection. Otherwise a nontrivial block exists ($020\leftrightarrow101$ or $1001\leftrightarrow0110$), so mixing its point with an endpoint gives $\Phi>0$ at every interior filling.

See [review.md](review.md) for provenance, limitations and verification priorities.
