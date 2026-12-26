# Internal review of PC-3409

**Risk of imposing structure on the adversary.** The verifier only tests a distributed POVM order split. A competing implementation does not have to use the exhibited Kraus maps. Missing labels and kernels are consequences of the measured effects via domination, hence hold for every positive split. Dropping the auxiliary outcomes would lose the marginal constraints.

**Attempt with one basis.** Diagonal blocks alone would allow arbitrary different operators on the different labels, e.g. two unequal positive diagonal entries. The second copy works because the two sets of compressed vectors differ by a map in the *same outcome's kernel*. Merely doing separate runs in two bases would not establish this consistency.

**Conventions.** The Choi matrix is input first. On substitution, its entries are sums of $K_{o,i,x}\rho_{xy}\overline{K_{p,j,y}}$. This checks complex conjugations in (6) and (7). A separate numerical sanity check used complex Fourier outputs of size 3 and 5, and the lift with terminal dimensions 1, 2 and 3. These checks of conventions are illustrative. The proof uses the explicit formulas, including the global transpose under the alternative process convention.

**Last party and order.** The partial trace in (9) has the factor $h$ from tracing the terminal identity, cancelling the divisor in (8). Keeping only one terminal outcome would leave that marginal unconstrained. The process normalization constraints of each lifted summand must be deduced using validity of their sum, before dividing by their traces. Zero terms cause no difficulty.

**Perturbations.** A dominated matrix with small diagonal mass on one label can have off-diagonal amplitude proportional to the square root of that mass. The proof therefore keeps the square root throughout. It groups the auxiliary outcomes before estimating their errors. The tolerance concerns a sum of operator-norm errors on all effects.

**Noise parameter.** $r$ gives weight $r/(1+r)$ to white noise. The matrices use the control-only final input of the traced-target switch. The proof of (12) uses two independent feasibility directions. A witness checks separation and a positive split checks membership. Leading minors and all equalities use exact integers. The checker also tests the qubit instrument completion in a quadratic number field. The general proof of (1) is analytic and is not inferred from those finite examples.

There is no claim about minimal dimension, the optimal noise radius for general perturbations, or arbitrary multipartite causal decompositions.
