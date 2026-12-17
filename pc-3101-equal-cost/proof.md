# A sharp cubic cooling scale for a class of quantum clocks

The question in [PC-3101](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3101) concerns **all** bounded-strength geometrically local Hamiltonians. We establish a matching exponent for the following restricted family. In particular, faster mixing of the gate set or changing scalar propagation weights within this architecture cannot raise the known lower exponent. This does not determine the unrestricted exponent.

**Correction to [#2303](https://github.com/OpenRSI-Foundation/physics-commons/issues/2303).** In (1) we require equal costs for the two matched values of every internal pair. This replaces the unrestricted cost wording of the [initial version](https://github.com/DTitovAI/physics-commons-research/tree/f9ee694eed7e9bbfffe7bb7b56f6f276d9d7109a/pc-3101-clock-bound). Thanks to [DelicateNorman, review #2358](https://github.com/OpenRSI-Foundation/physics-commons/issues/2358) for identifying the gap and for the separate argument for the exponent with unequal costs. That extension is due to the reviewer. The theorem here uses the equal-cost assumption throughout.

## 1. Model and theorem

Place two arms of $n\ge2$ sites end to end, with their sites $n$ adjacent. Each site has a data register of dimension at most $d$ and a clock with symbols $0,*,1,\ldots,m$, $m$ fixed. Write a symbol by its left and right bits, in the order moving towards the center:
$$
 0=00,\quad *=11,\quad i=10\quad (1\le i\le m).
$$
A symbol $i$ is a head of color $i$. These are orthogonal local states. Take the following Hamiltonian on the entire tensor product.

* Diagonal costs on the leftmost bit $l_1$, rightmost bit $r_n$ of each arm and on each pair $(r_j,l_{j+1})$. One standard choice is a unit penalty for $l_1=0$, $r_n=1$ or mismatched neighboring bits. For each internal pair separately, its bounded real cost $d_j$ must satisfy $d_j(00)=d_j(11)$. This common value can depend on the bond. The two mismatch costs may differ. Bounded real endpoint costs remain unrestricted.
* At site 1 of each arm, a positive color test with a zero eigenvector, acting only when a head is present.
* On every bond $j,j+1$ within an arm use the positive propagation term $\sum_i K_{ji}K_{ji}^\dagger$, where $K_{ji}$ maps the two-site data space into clocks times data by
$$
 K_{ji}=a_j|i,0\rangle\otimes I-b_j|*,i\rangle\otimes U_{ji}.
$$
The weights are positive, uniformly bounded above, and independent of color. They can depend on size, arm and bond. There is **no** positive uniform lower bound required. Each $U_{ji}$ is an arbitrary two-site data unitary.
* The central contact $V$ acts only when both terminal sites carry heads. It is then any positive operator on the two colors having a nonzero kernel. Its kernel need not contain a product state.

Bound all local norms uniformly. One common constant rescaling meets the strength convention of the card. Onsite terms can be assigned to adjacent bonds. Write $b$ for the number of geometric bonds crossing a spatial bipartition of the chain, including the central bond if cut. For $\rho=e^{-\beta H}/Z$ and natural logarithms the result is
$$
 I_\rho(A:B)\le \min\{2n\log[(m+2)d],\ (m+2\log 2)b+2\log m+C\beta/n^2\}. \tag{1}
$$
In particular $I\le C' b(1+\beta)^{1/3}$ (the empty cut has zero information). [The construction](lower.md) attains order $\beta^{1/3}$ for one cut along a sequence of sizes, using the expander theorem of [Anshu, Balasubramanian, Haferkamp, Harrow and Tan (ABHHT)](https://arxiv.org/abs/2609.01605). For the family allowing the fixed local dimensions in that construction the critical exponent is exactly $1/3$. The lower exponent itself is due to ABHHT. The matching upper bound is the main assertion here.

## 2. Exact decomposition including all errors

The exterior bits and each bond's **mismatch flag** are conserved. Propagation changes only the middle pair from $00$ to $11$ or back in bit notation. On a mismatched bond the two actual bits are separately constant. Refine the sectors by these actual values. Between mismatches, all internal pairs agree. Since a site's bits never increase, the interval is frozen zeros, frozen stars, or a string of stars followed by exactly one head and then zeros. The ends decide which, and the increasing case is impossible. This is a decomposition of the full Hilbert space, including every pattern of failed checks. On a mismatch no hopping term acts. The data of distinct intervals are disjoint.

First delete $V$ to form $H_0$. In each moving interval, apply a change of basis on data controlled by position and color. At its first position use identity, and at each next position multiply the previous basis on the left by the corresponding forward gate. This conjugates the propagation to
$$
 P=\sum_{j\ {\rm internal}}(a_j|j\rangle-b_j|j+1\rangle)
                 (a_j\langle j|-b_j\langle j+1|) \tag{2}
$$
tensored with the identity on data and colors. At the interval beginning at site 1, the initial test is unchanged. There are no initial tests on other intervals. $P$ has a zero mode by the recursion $a_j x_j=b_jx_{j+1}$. Every interval operator after dropping the bit costs thus has minimum zero. All bit costs are sector constants since on every matched bond either value incurs the same cost, and elsewhere the actual bits are fixed. One may subtract the full scalar, of either sign, from both operators compared in that sector. No factor depending on the scalar survives this comparison.

## 3. The central contact costs at most two color registers and $O(\beta/n^2)$

Let $Z_0=\operatorname{Tr}\exp(-\beta H_0)$. We show
$$
 Z_0/Z\le m^2\exp(C\beta/n^2). \tag{3}
$$
Work in a single sector. Unless both last intervals move there is no contact. Otherwise keep their data (joint dimension $D$) and both position variables, and use the basis from §2. Let $P_L,P_R$ denote the scalar walks. The decoupled partition contribution of the two intervals after removal of sector constants is at most
$m^2 D\operatorname{Tr} e^{-\beta P_L}\operatorname{Tr}e^{-\beta P_R}$, by dropping positive initial tests and applying eigenvalue monotonicity.

Here is a lower estimate with the contact retained. Let $J_0$ be an isometry from the joint data to colors times data, adjoining one fixed allowed initial color on each arm (any color if no test). At the pair of terminal positions choose another isometry $J_1$ whose image lies in the kernel of the conjugated contact. Its dimension is available since the physical contact annihilates at least one joint color times all data. Extend the identification $J_0 v\mapsto J_1 v$ to a unitary and take a Hermitian logarithm $K$, so $e^{iK}J_0=J_1$ and $\|K\|\le\pi$.

In a last interval reaching the first site set $t(j)=(j-1)/(n-1)$, and in every shorter last interval set $t(j)=1$. For a pair of positions $x=(j,k)$ set
$$
 J_x=e^{i t_L(j)t_R(k)K}J_0.
$$
This choice kills all initial tests and the contact wherever they act. It changes in norm by at most $\pi/(n-1)$ across a position edge. Use trial vectors with components $\phi(x)J_x v$, taking a real orthonormal scalar eigenbasis $\phi$ of the Kronecker sum of the walks and an orthonormal data basis $v$. The resulting vectors are orthonormal. On an edge $x,y$ the energy difference from the scalar test is exactly
$$
 a_j b_j\,\phi(x)\phi(y)\,\|(J_x-J_y)v\|^2
$$
with the weights of that edge. Reality is important. We need a diagonal expectation bound, not a quadratic operator error for complex coefficients. Using $2|\phi(x)\phi(y)|\le|\phi(x)|^2+|\phi(y)|^2$ and degree at most four, the total energy is at most the scalar eigenvalue plus $C/n^2$. Jensen on each vector yields $\langle e^{-\beta H}\rangle\ge e^{-\beta\langle H\rangle}$. Summing the tests yields the matching lower trace bound with prefactor $D e^{-C\beta/n^2}$. Other interval factors and sector constants cancel in the comparison. Sum over sectors to obtain (3). A short interval has no steep cost because its initial test is absent.

## 4. Arbitrary cuts

The extra hypothesis is essential to this argument. In the two-site counterexample in [#2358](https://github.com/OpenRSI-Foundation/physics-commons/issues/2358) the moving block before deletion is $\left(\begin{smallmatrix}1&-1\\-1&2\end{smallmatrix}\right)$, with least eigenvalue $(3-\sqrt5)/2$, and after deletion it is $\operatorname{diag}(0,1)$. The diagonal in the former depends on position beyond the walk contribution. The full trace ratio for that arm is at least $\exp(\beta(3-\sqrt5)/2)/9$. Hence a uniform log-ratio estimate cannot follow from interlacing there. In the restricted family the zero mode from §2 after subtracting the common scalar supplies the required trace denominator.

From $H_0$ delete all propagation terms on bonds cut inside an arm, retaining **all** diagonal costs. Call the result $H_c$. Then $H-H_c\ge0$. In a fixed sector of §2 the same change of basis works with missing hoppings. In each moving interval factor out the data identity. Removing $s$ edges changes the positive position-color matrix by rank at most $ms$. By min-max interlacing the new heat trace exceeds the old by at most $ms$ for any $\beta>0$ (shift at most $ms$ eigenvalue indices and use $e^{-\beta x}\le1$ for $x\ge0$). The old trace is at least 1 by the zero mode including the initial test. Multiplying the ratios within sectors and summing gives
$$
 \log Z_c-\log Z_0\le mb.
$$
The omitted propagation terms had to be removed before the conditional product argument. Deleting diagonal penalties as well could give a spurious extensive free-energy difference.

In physical coordinates, on each removed bond both endpoint bits $r_j,l_{j+1}$ now separately commute with $H_c$. All remaining terms across the cut are costs of such bits. Conditional on these bits the Hamiltonian splits, and its Gibbs state $\sigma$ is a convex combination of product states $\alpha_i\otimes\omega_i$ with weights $p_i$, using at most $M=4^b$ terms. The product $\tau=(\sum p_i\alpha_i)\otimes(M'^{-1}\sum\omega_i)$ for the actual $M'\le M$ terms dominates $\sigma/M'$. By the relative entropy identity for product references, operator monotonicity of log and (3),
$$
 I_\rho(A:B)\le D(\rho\|\tau)\le D(\rho\|\sigma)+\log M
 =\log(Z_c/Z)-\beta\operatorname{Tr}\rho(H-H_c)+\log M
 \le mb+2\log m+C\beta/n^2+b\log4.
$$
The dimension of the smaller side gives the other term in (1). Use it for $n\le (1+\beta)^{1/3}$ and the displayed bound otherwise. Neither a low-energy projection nor a temperature-dependent bound on the total number of clock errors is needed.
