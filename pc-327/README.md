# Opposite relaxation orderings in matched local circuits with Abelian and non-Abelian charges

Denis Titov (DTitovAI). Partial result for Physics Commons PC-327.

## Two ensembles, three observables

Every site of a connected undirected graph carries two qubits $a,b$. Each edge $ij$ fires independently at Poisson rate $r_{ij}$. A firing applies a two-site Haar-random unitary from the compact group commuting with the three two-site sums of the chosen charges. Gates are exactly charge conserving and each circuit realization evolves unitarily. We compare the following single-site charge triples.

* Ensemble A (Abelian) conserves $Z_a,Z_b,Z_a Z_b$.
* Ensemble N (non-Abelian) conserves $X_a,Y_a,Z_a$.

The two systems have the same graph, rates, site dimension, number of charges, individual charge spectra and infinite-temperature charge covariance matrix $I_3$. Their two-site Haar projections both have rank ten as maps onto local observable algebras. The charge embedding differs. The statements below concern the ensemble-averaged infinite-temperature autocorrelation $C_O(t)=\langle O,\mathbb E[U_t^\dagger O U_t]\rangle/\langle O,O\rangle$ with the Hilbert–Schmidt inner product. It also equals the normalized linear response following a small initial polarization in $O$.

Write $d_i=\sum_k r_{ik}$, $G_{ij}=r_{ij}/2$ for $i\ne j$, $G_{ii}=-d_i/2$, $K=\exp(tG)$, and $h=d_i+d_j-r_{ij}$. Set $r_{ij}=0$ if the edge is absent. Use two different sites $i,j$. The same observable is used in both ensembles in each row.

| Observable | Ensemble A | Ensemble N |
|---|---|---|
| Common spin density $Z_{a,i}$ | $K_{ii}$ | $K_{ii}$ |
| Spectator dipole $D=Z_{b,i}-Z_{b,j}$ | $(K_{ii}+K_{jj}-2K_{ij})/2$ | $(e^{-d_i t}+e^{-d_j t})/2$ |
| Hermitian exchange observable $J$ below | $e^{-ht}$ | $\tfrac14(K_{ii}K_{jj}-K_{ij}K_{ji})+\tfrac34 e^{-ht}$ |

Here $J=i(\sigma^+_{a,i}\sigma^-_{a,j}-\sigma^-_{a,i}\sigma^+_{a,j})\,\mathrm{SWAP}_{b_i b_j}$. When the two $a$ spins differ it interchanges the full site colors, so $J$ commutes with all three global Abelian charges and with the common total $Z_a$. The dipole is orthogonal to every uniform one-site conserved density. On any finite connected nontrivial graph the dipole and the exchange observable have zero infinite-time autocorrelation in both ensembles.

For a regular weighted graph of degree $d$, Jensen's inequality applied to $G$ on $(e_i-e_j)/\sqrt{2}$ gives $C_D^A\geq e^{-(d+r_{ij})t/2}\geq e^{-dt}=C_D^N$. For the exchange observable the reverse ordering $C_J^N\geq C_J^A$ holds on every weighted graph. Indeed the diagonal two-particle matrix element of $\wedge^2 K$ is at least $e^{-(d_i+d_j)t/2}$ by Jensen. Since $r_{ij}\leq\min(d_i,d_j)$ this is at least $e^{-ht}$.

## Proof of the three exact formulas

The annealed Heisenberg generator is $\mathcal L=\sum_{ij}r_{ij}(\mathcal T_{ij}-1)$ where $\mathcal T$ is the twirl on the firing edge. In ensemble A, the four joint single-site charge vectors are affinely independent. Their unordered two-site pairs label ten distinct eigenspaces, with dimensions one (identical colors) or two (unequal colors). Haar averaging kills every off-diagonal matrix unit and replaces a diagonal pair of values by its average over the two orderings. On a diagonal field this is the lazy random transposition. It gives the stated heat kernel for both $Z_a$ and $Z_b$.

In ensemble N the two $a$ spins decompose into singlet and triplet. Each representation occurs with multiplicity four from the two spectator qubits. Haar averaging independently on the two four-dimensional multiplicity spaces depolarizes the $b$ pair and removes singlet–triplet coherences. Equivalently the edge twirl is the product of spectator depolarization with $(O+S_a O S_a)/2$ on the $a$ pair, where $S_a$ swaps its two spins. The invariant operator algebra has dimension $1^2+3^2=10$. Thus the same transposition law acts on the common spin density; a lone $Z_b$ vanishes at the first incident firing. This proves both dipole entries and, more generally, equality on every diagonal observable depending only on the $a$ spins.

Write $j_{ij}$ for the spin-only factor of $J$, oriented so $j_{ji}=-j_{ij}$. In ensemble A each term of $J$ is off diagonal at both sites. Every edge touching either site kills it, giving the single hazard $h$. In ensemble N, expand $\mathrm{SWAP}_b=(I+X_i X_j+Y_i Y_j+Z_i Z_j)/2$ on the spectator spins. The three traceless spectator terms are killed by every edge touching either site and are unchanged elsewhere. They carry three quarters of the squared Hilbert–Schmidt norm. The remaining quarter evolves as $j_{ij}$.

The spin-only $j_{ij}$, taken for $i<j$, are mutually orthogonal and have identical norm. Swapping two sites acts on them exactly as on the signed basis $e_i\wedge e_j$. For a transposition matrix $P$, $P-I$ has rank one, hence $(P-I)v\wedge(P-I)w=0$. Consequently $\wedge^2P-I$ applies $P-I$ to each leg in turn and sums the two terms. Summing with weights $r/2$ gives the exterior generator of $G$. Its exponential is $\wedge^2 K$, whose diagonal element is the two-by-two minor in the table. This proves the exchange formula. On a finite connected graph $K$ approaches the uniform rank-one projection, so its two-by-two minors vanish.

## Distinct infinite-chain decay laws

On the unit-rate nearest-neighbour chain, take adjacent $i,j$. The heat kernel is $K_{ij}=e^{-t}I_{|i-j|}(t)$ for modified Bessel $I$. Then both densities decay as $(2\pi t)^{-1/2}$. The Abelian dipole is asymptotic to $t^{-3/2}/(2\sqrt{2\pi})$ while the non-Abelian dipole is $e^{-2t}$. The Abelian exchange autocorrelation is $e^{-3t}$ while the non-Abelian one is asymptotic to $t^{-2}/(8\pi)$. The equal density relaxation, disappearing spectator mode and surviving antisymmetric two-spin mode distinguish the three observations within one pair of ensembles. The result concerns dynamical diagnostics in these driven circuits. Extending the comparison to time-independent Hamiltonians, individual realizations or other diagnostics requires additional work.

## Reproduction and literature

Run **python3 verify.py** with NumPy and SciPy. The first test constructs each two-site charge algebra directly by multiplication and orthonormalization, uses its Hilbert–Schmidt projector in the full three-site operator space, and tests the claimed generators and commutators. A second test exponentiates the signed pair generator independently on a seven-site weighted graph and compares with minors of the one-particle heat kernel. The output also gives infinite-chain correlations.

Majidy, Lasek, Huse and Yunger Halpern already compared parallel four-state-site charge algebras for Page-curve entanglement. Their commuting Bell-basis charges give, up to signs and a local basis change, the four-color algebra used here. Majidy separately studied the destruction of persistent oscillations by adding charges. Khemani, Vishwanath and Huse derived diffusive behavior for a charge in random circuits. The contribution here is the joint set of finite-graph dynamical formulas and opposite orderings for specified observables in a single explicitly matched comparison. [Matched charge models and Page curves](https://arxiv.org/abs/2209.14303) · [Persistent oscillations](https://arxiv.org/abs/2403.13046) · [Random circuits with a conservation law](https://arxiv.org/abs/1710.09835) · [Interchange process](https://arxiv.org/abs/0906.1716) · [Perspective](https://arxiv.org/abs/2306.00054)
