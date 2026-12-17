# Circuit construction and a matching obstruction

## Fixed-depth construction

Let $B(s)$ be a possibly time-dependent interaction of range $\rho\ge1$ and uniformly bounded incident norm with one size weight. Its unit-time propagator is approximable to operator error $O_N(L^{-N})$ at depth $3^D$ with gates of diameter $O_N(\rho\log(2L))$. We give the factorization to specify the circuit convention.

In the first coordinate split the box into slabs of width $b=\lceil C_N\rho\log(2L)\rceil$, merging a short last slab with its neighbor. If there is only one slab pass to the next coordinate. Let $B^0$ keep only within-slab terms. Around each seam take a collar of width $\lfloor b/4\rfloor$ on each side. These collars are disjoint and contain the supports of all crossing terms at their own seams. Write $U$ and $U^0$ for propagators.

The generator of $(U^0)^*U$ is $(U^0)^*(B-B^0)U^0$. On each crossing term replace the evolution by the restriction of $B^0$ to the corresponding collar. Duhamel's formula compares the two observable evolutions by integrating the commutator of a collar-evolved term with the omitted terms. Those that matter meet the collar boundary, at distance at least $b/4-2\rho-2$ from the original support. Bound the commutator by (6) with range $\rho$, sum the omitted norms using $O(n)$, and sum the crossing norms with support size using $O(n)$. This costs at most $C n^2 e^{-c b/\rho}$ in the correction propagator. The resulting collar evolution is the product of the disjoint restricted corrections $(U^0_{\rm col})^*U_{\rm col}$, where $U_{\rm col}$ uses the full interaction restricted to the collar. These are two parallel layers after the slab factor, counting products in operator order. Thus the problem reduces to at most three layers of evolutions on rectangles, each short in the first coordinate. Recurse on the remaining coordinates, including for adjoints. At fixed $D$ the errors accumulate at most a polynomial in $L$ times the exponential (or sum the squares of disjoint volumes per layer). Choosing $C_N$ large proves the assertion. If $b>L$ the whole coordinate is already short. Termwise symmetry passes to every gate.

For the full transport of [proof.md](proof.md), first drop supports of diameter $>R$. Each such term contains a pair farther than $R$. Hence the sum of their norms is bounded by $C n R^{D-\alpha}$ from (1). Duhamel and the construction with $\rho=R$ give the first claim of Theorem 2. For the state version take $\rho=C_N R\log^2(2L)$ from [state.md](state.md).

## A family requiring long gates

Fix any depth $d_0$ and constant $C_0>0$. On cubes of side $L$ take
$$
 r=\lceil B L^{D/(2\alpha-D)}\rceil,\qquad B>2d_0 C_0+2 .
$$
Tile with disjoint cubes of side $4r$, ignoring incomplete cells. There are $M\ge c_D (L/r)^D$ cells for all sufficiently large $L$. In each cell put a left cube and a right cube of side $r$, with first-coordinate offsets $0,2r$ and all other offsets zero. All left sites lie at distance at least $r$ from **all** right sites, also across cell boundaries. Each side has $k=r^D$ qubits. Use onsite fields $|1\rangle\langle1|$ throughout. In each cell add
$$
             s\,W=s\,\lambda r^{-\alpha}
                  \sum_{i\text{ left},j\text{ right}} X_i X_j
$$
for Pauli $X$ and fixed small $\lambda>0$. All terms and derivatives satisfy a uniform pair envelope since within-cell pair distances are $O_D(r)$. The path starts in a product state. In a cell $\|W\|\le\lambda r^{2D-\alpha}\le\lambda$, so its gap stays at least $1-2\lambda$ by eigenvalue perturbation, as does the global gap by independence. One can set the interaction to zero in small boxes that contain no complete cell.

At $s=1$ write the cell vector as $a|0\rangle+\eta$ with the all-zero vacuum, $a\ge0$, $\eta\perp|0\rangle$. Let $Q$ project off the vacuum, $H_f$ denote the free field, and $E$ be the shifted cell ground energy with $|E|\le\|W\|$. Then
$$
 \eta=-a[Q(H_f+W-E)Q]^{-1}W|0\rangle,\qquad
 \left\|\eta+\tfrac a2 W|0\rangle\right\|
     \le a\,\frac{\|W\|}{1-2\|W\|}\|W|0\rangle\|.
$$
Inverses are on $Q$. The bound follows by the resolvent identity since the $k^2$ orthogonal summands of $W|0\rangle$ have free energy two. Its norm is $\lambda r^{D-\alpha}$. Thus $a$ stays bounded below, and for $\lambda\le1/16$ the probability of odd excitation number on **each** side is at least $c\lambda^2 r^{2D-2\alpha}$ and less than $1/2$. Indeed the leading vector is odd on both sides, and the total parity is even by uniqueness and continuity. The Schmidt matrix is block diagonal in parity. Its largest squared singular value is therefore at most $1-c\lambda^2 r^{2D-2\alpha}$.

A depth-$d_0$ circuit with gate diameter at most $C_0 L^{D/(2\alpha-D)}$ has disjoint backward cones for the two unions of sites. For any pair of observables on the respective unions, conjugation localizes them to disjoint sets, so the product input gives factorized expectations. The output marginal on the unions is a product across left versus right, even allowing local product ancillas and discarding them. The target marginal there is pure, a tensor product of $M$ cell states, since spectators are uncoupled. Testing its projector on any such product marginal gives probability at most
$$
 \left(1-c\lambda^2 r^{2D-2\alpha}\right)^M
 \le\exp[-c'\lambda^2 L^D r^{D-2\alpha}] .
$$
This is bounded away from one for the chosen fixed $B$. The same measurement distinguishes the global states. For any proposed smaller power one can also choose a strictly intermediate power for $r$ and obtain vanishing overlap.

For the converse to the budget statement, if $b_L/L^{\kappa_*}$ fails to tend to infinity, some fixed $C_0$ bounds it along an unbounded subsequence. Use the preceding example on that subsequence. The family may depend on the proposed constant and depth, as appropriate to a **uniform** guarantee. It also gives a single adversarial sequence for any fixed smaller power. To exclude any finite prefactor and depth on one sequence at the boundary, use $B=3+\nu_2(L)$ where $\nu_2$ is the two-adic valuation. Every integer $B\ge3$ occurs along an unbounded subsequence, on which the preceding argument applies with that constant. The example concerns finite-volume families as in the card.
