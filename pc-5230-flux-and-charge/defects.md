# A winding band with ordered defects

This comparison tests the role of interactions and of the open-spectrum assumption in [PC-5230](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5230). Use all sufficiently large $L$ and $N=\lfloor(L-1)/2\rfloor$. Put $a=L-2N$, which is one for odd $L$ and two for even $L$. Use the **same** translation-invariant terms for all lengths.

## 1. Local rules

On the ring let $F$ count the occurrences of $11$ plus the occurrences of $100$, with overlaps counted. The second count is exactly the number of maximal zero runs of length at least two. Use diagonal energy $20 F$. Include all translates of these hopping rules

$$
 100101 \ \longleftrightarrow\ 101001,\qquad
 1000101 \ \longleftrightarrow\ 1010001 .
$$

Each forward arrow moves a particle left by $b=1$ or $2$ respectively. Use forward amplitude $2^{-b}$ and backward amplitude $2^b$. Equivalently, take the fermion hopping operator between the two changed sites multiplied by occupation projectors at every unchanged site of the displayed word. No particle is crossed inside that word. Use the usual fermionic sign at the seam and multiply by $e^{id\phi/L}$ in the uniform gauge for signed displacement $d$. This is unitarily equivalent to an ordinary charge twist. Delete all terms whose supports cross the cut for the open chain. In particular we also cut the diagonal interaction. This is a homogeneous imaginary gauge with $g=\log 2$ and a real symmetric open parent.

The forward rule translates a run of $b+1$ zeros two sites to the right, trading it with a single zero across a one. The end bits are unchanged, so the numbers of equal bonds of each type and the number of long zero runs are unchanged. In particular $F$ is invariant on the ring.

## 2. Uniform point gap and exact index

There are exactly $a$ more $00$ bonds than $11$ bonds by counting incidences. Thus $F\ge 1$. At $F=1$ there are no $11$ bonds and exactly one run of $a+1$ zeros, all other gaps between particles being single zeros. There are $L$ translates, distinguished by the start of the long run. In this subspace let $U$ perform its forward shift by two, including the fermionic sign but without flux or bias. This is a signed permutation. At $E_L=20$ the restricted matrix minus the reference is

$$
  2^{-a} e^{-ia\phi/L} U+2^{a} e^{ia\phi/L} U^{-1}.
$$

Every eigenvalue has modulus at least $2^a-2^{-a}\ge3/2$. The same holds as the first coefficient is continuously reduced to zero. The determinant stays periodic throughout this homotopy by the ordinary integer charge twist. At the endpoint the determinant is a nonzero constant times $e^{ia\phi}$. Thus $W_L=a$ with this flux convention. For even $L$ the shift by two consists of two cycles, both of which contribute.

For $F=f\ge2$, each long run contributes at most one forward and one backward move, of total row magnitude at most $17/4$. Shorter or longer environments can disable moves. All row sums off the diagonal are at most $17 f/4$. For each eigenvalue subtracting the reference the real part is at least $20(f-1)-17f/4\ge 23/2$ by the maximal-coordinate eigenvector bound. The contribution of these sectors has zero winding by contracting all their hoppings to zero. The bound $3/2$ is therefore uniform in size and real twist. The winding comes from only $L$ out of $\binom LN$ states.

## 3. Cut chain

For an open binary word let $s_i=2n_i-1$. Form its ordered list of nonzero entries of $(s_i+s_{i+1})/2$ for $1\le i<L$. Each permitted move slides one or two consecutive negative entries without passing another nonzero entry. Boundary occupations of its support stay fixed. Thus this ordered list is an exact invariant even near the cut. Let $B$ denote the largest absolute partial sum of this list, including the empty sum. Since

$$
 \sum_{j=1}^i s_j=\sum_{j=1}^{i-1}(s_j+s_{j+1})/2+(s_1+s_i)/2 ,
$$

all physical prefix sums have modulus at most $B+1$. Conversely $B$ is at most one plus the largest absolute physical prefix sum. By summation by parts, using $\sum x_j=0$ and $x_{j+1}-x_j=1/L$,

$$
 |D|=\tfrac12|\sum x_j s_j|\le \tfrac34(B+1).
$$

This diagonal bound holds for every normalized vector supported on the list sector. The reciprocal open Hamiltonian is Hermitian within each such sector. Applying the diagonal gauge to an orthonormal eigenbasis there and normalizing gives a complete right eigenbasis respecting the sectors. The bound on $|X|$ in that basis is $3(B+1)/(4N)$.

To count the dimensions, take independent fair signs and condition on their sum being $-a$. The resulting law is uniform on the $N$-particle strings and the conditioning probability is at least $1/[2(L+1)]$ by the central binomial coefficient and the adjacent ratio. The probability of any absolute prefix sum exceeding $L^{2/3}$ before conditioning is at most $2L\exp(-L^{1/3}/2)$ by the exponential moment bound $\cosh t\le e^{t^2/2}$. It remains negligible after conditioning. Consequently a fraction $1-o(1)$ of that right basis has $|X|=O(L^{-1/3})$. In particular the strong winding need not produce a positive fraction in a basis resolved by these conserved labels.

The spectrum is genuinely degenerate. For example take three macroscopic occupied runs with fixed lengths in fixed order, separated by two zero gaps each longer than three and with their total length fixed. Shifting the division between the gaps leaves the end runs fixed at the ends of the line. No hop is possible and the diagonal energy is identical, also after cutting. More generally a bounded-range translation-invariant diagonal perturbation cannot split all such degeneracies. Take all runs longer than twice its range. Local word counts then depend only on total lengths of the two symbols, run counts and the end symbols. This rules out repairing simplicity in this example by just tuning such diagonal couplings.

This construction does not give the requested simple-spectrum counterexample. An unresolved degeneracy also allows linear combinations of vectors from different sectors. We only assert the displacement count for bases respecting the lists.
