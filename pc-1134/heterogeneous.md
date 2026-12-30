# What is specific to the heterogeneous case?

This note accompanies the [proof](proof.md), in the units of that paper. The existence statement has two alternatives. We use end reservoirs. No restriction to a preassigned smooth interaction is imposed in the written collision alternative. The mechanical example has singular transmitting sections. If a smooth bulk flow on a standard Cartesian product were required, this proof would not suffice.

## A nonmixing disordered example

A cell of type A has two equal strips at each of its links. A cell of type B has three equal strips at each link. Their resistances are 6 and 4 respectively. Choose one parity of cells uniformly at random. On that parity assign independent fair A or B labels and put A everywhere else. This chooses the static sample once. No label is refreshed during its evolution.

The resulting law is stationary and ergodic under shifts by one cell. A shift-invariant event restricted to each parity is invariant under a Bernoulli shift by two cells and so has probability zero or one there. These two probabilities agree because a one-cell shift interchanges the parities. The law is not mixing. At any two distinct cells an even distance apart, the probability of seeing B at both is $1/8$, whereas the product of the marginals is $1/16$. The resistance accumulated over $2n$ consecutive cells is $12n-2K_n$ where $K_n$ counts the B labels among $n$ independent fair trials. Subtracting $11n$ gives a simple symmetric walk in $n$, unbounded almost surely. This follows also from the occurrence of arbitrarily long runs of A. Consequently a uniformly bounded corrector argument for this example would be invalid.

At length $2n$ the [finite-sample formula](proof.md) gives the bath current and finite ring coefficient
$$
 J_{2n}=\frac{T_H-T_C}{12n-2K_n+1},
 \qquad \kappa_{2n}^{\rm ring}=\frac{2n}{12n-2K_n}.
$$
Almost surely $K_n/n\to1/2$. Adding a single cell only changes total resistance by a bounded amount. The bath conductivity is $2/11$. The thermodynamic-first canonical integral has this same value by §§4–5. This last assertion needs (10)–(11). Taking first the infinite-time answer on each finite ring would not prove it. Averaging homogeneous conductivities would give $3/(4\cdot6)+1/(4\cdot4)=3/16\ne 2/11$. Both cell types are palindromic, so the local active Gibbs conclusion holds as well.

## A different finite-size calculation

At fixed schedule in equilibrium and $T=1$, let $A$ be the accumulated integrated current since a cut and $c_k=\operatorname{Cov}(X_k,A)$. At a contact $i,j=i+1$ set $d=p(c_i-c_j)$. The changes are
$$
 c_i\mapsto c_i-d-p/2,\qquad c_j\mapsto c_j+d+p/2,\qquad
 \operatorname{Var}(A)\mapsto\operatorname{Var}(A)+d+p/2.
$$
Indeed the conditional mean of the next impulse is $p(X_i-X_j)/2$ and the post-event covariance is (6). The period map of $c$ is affine. Its linear part is a product of stochastic pair averages, with a positive diagonal and connected nearest-neighbor support, so its powers converge on the zero-sum space to zero. Starting with $c=0$, the variance increment per period therefore tends to its value at the unique zero-sum periodic fixed point. Divide this increment by $2L$. This is the time-averaged variance check, independent of solving a separate Poisson equation for every origin impulse. It is not a proof of sharp-cutoff convergence in infinite volume.

[The exact script](heterogeneity.py) compares this calculation and the direct stationary bath solve with (1)–(3). Three cells have $3^3$ type lists (the third type uses widths $(1/3,2/3)$ at one contact and equal halves at the other), and $3!\,2^3$ relative schedules. Each schedule chooses which of each timer's two contacts occurs in the first half of the period, and their order. The other contacts occur half a turn later. The [output](heterogeneity.txt) includes a four-cell check. For AAAB the current at temperature difference three is $3/23$ and the ring coefficient is $2/11$. Dropping the contact resistance or changing the zero-lag factor fails the tests.

The $1/6$ homogeneous value by itself is not a novelty claim. See [Purohit](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.tex) for the equal-strip construction and [Chen](https://github.com/bochencs/pc1134-fourier-law-nonlinear-hamiltonian-collision-chain/blob/f18df2b9186c5548b0ff2de4af750dc72cec8460/FOURIER.md) for a nonlinear end-reservoir example with absolute convergence. The new scope proposed here is described in §7 of the main text.

## Exact homogeneous overlap

Take $N\ge2$ equal strips on every link. Our parameters give $p_e=(N-1)/(2N)$ and $r_e=(N+1)/(N-1)$. In the two-reservoir theorem of the cited Purohit paper use $2L+1$ atoms, $k_B=1$, one-dimensional lattice spacing $1/2$ and slot length $1/2$. The full round then has length one. The earlier current is
$$
 (T_H-T_C)\frac{N-1}{(N+1)(2L+1)-2}
 =\frac{T_H-T_C}{1+2L(N+1)/(N-1)} .
$$
This coincides with our entire homogeneous finite-current formula for equal strips, including the contact term. The conductivities also coincide. This compares the observables under common units, without equating the clocks or boundary mechanisms. A new claim therefore requires the spatial variation, as in the example above. Treating the two homogeneous samples separately does not by itself prove the equilibrium current limit for the nonmixing chain.
