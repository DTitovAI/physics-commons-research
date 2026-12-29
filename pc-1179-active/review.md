# Internal attempts to invalidate the result

These tests are internal to this work. There is no claim of external verification. Equation numbers refer to [the paper](proof.md).

## Which probability is taken?

The Poisson law of the supplied column has a positive atom at zero. The first test was to discard all such samples. The conditional problem still has the full range of exchange fractions and random graphs on the remaining columns. At equilibrium just one input user bounds the supplied concentration, but that user's price may be extensive. The erased-neighbor test (8) compares the other coordinates without a bound on that price. All conditioning in Sections 2–7 is on occupancy, or on the input incidence column. A rare selection of relaxing samples could bias the result. For the dynamical claim we require the relaxation regime in the statement.

## Does the root law change if there is a giant component?

A calculation based only on sizes of finite components would fail there. The error (10) uses total incidence count with no dependence on component diameter. A second way to check the uniqueness mechanism is to consider two feasible decorated equilibria on one limiting bulk graph, coupled so that averaging a quantity summed along incident edges gives the same answer at either end with the correct vertex weights. The weights per original column are $1/2$ per retained group and $a$ at consumers. Sum $(N_i-N'_i)(R_\alpha-R'_\alpha)$ along incidences. At a consumer the sum is nonnegative by the complementary inequalities. At a column it is $-j_g(R_\alpha-R'_\alpha)^2/(R_\alpha R'_\alpha)$. For integrability each cross term involving $N_i$ costs at most $N_iT_i\le Jd_i$ per row by feasibility. So the two root concentrations agree in such a coupling. This consistency check does not assume that a chosen infinite-tree boundary condition has the averaging property. The proof in the paper constructs the root law by finite local approximation.

## Can a row be almost binding but extinct?

Yes. Even an exact optimizer with a zero multiplier can have a binding row at a data-dependent supply. Testing positive growth on the equilibrium **including** that row loses all survivors. The comparison is against the optimizer with the tested row absent. Concentration of the active count at fixed inputs alone would still allow bias upon selecting the inputs. If a positive fraction of rows with zero prices were nearly binding, removing all those rows would expose independent thresholds in short intervals. The deterministic mesh in Section 4 absorbs the adaptive choice, including any tie in prices. Continuity of the distribution is essential for this argument.

## Is the metric in (14) legitimate?

A straight segment in the raw supplies would vary the testing vector. A correct integration keeps $\Delta_g/j_g$ constant. Expanding the two cross terms directly gives a coefficient $-c(\sqrt{j_1/j_2}+\sqrt{j_2/j_1})$ multiplying $(\Delta_1/\sqrt{j_1})(\Delta_2/\sqrt{j_2})$. Bounding twice the product by the sum of squares gives exactly the loss in Section 6. The distinguished column sees the additional constant supply. Its logarithmic derivative therefore has a separate factor $j_1/(M\kappa+j_1)$, accounted for in the finite comparison. Condition (1) can fail, for example when $a=10,\mu=1,\ell=0.99,r=1/8$. The lower bound then fails to prove uniqueness. This is no evidence of multiple solutions. At endpoints no inverse of a singular mixing matrix or logarithm of zero is used.

## Could the crossing happen more than once?

The order bounds alone allow this inside the bracket. The argument after (17) instead controls the increments of the entire mixed population, including sampled rows of degree at least two. At a positive increment in group 2 the gain from singletons exceeds five times the increment and the possible loss is below 1.2 times that increment. The construction uses the survival ratio per resource, which can differ from the fraction of all consumers that survive. It concerns the limiting ratio, with no finite-size decision at equality.

## Numerical controls

[check.py](check.py) bounds $e^{-z}$ by Taylor polynomials of degrees 25 and 26 with exact rational arithmetic. It checks strict sub- and supersolutions directly, with directed rounding before nested exponentials. The smallest positive coordinate margin in these tests exceeds $0.000032$. It checks constants in the slope comparison. [Results](checks.txt).

[stress.py](stress.py) independently maximizes the dual one price at a time by bisection, checks primal feasibility and complementarity, and compares the resulting allocation with (9)–(10) on 36 small graphs. It tests (8) after attaching an additional input of size 1000, the integrated lower response bound and all 350 one-row tests. The negative control applies a strict growth test to each row with that row retained. It misses all 117 positive prices. [Results](stress_output.txt). These floating point controls illustrate finite identities. The mathematical proof of convergence uses Sections 2–6.
