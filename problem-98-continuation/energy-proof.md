# Energy density in the original model at the target coupling

Write $N$ for the number of spins and normalize the intradimer exchange to one. At the physical couplings $g=63/100$, $h=9/100$, on every periodic box with even sides of at least four, the following inequalities hold for the ground-state energy:
$$
-\frac{47}{120}\ \le\ \frac{E_0}{N}\ \le\ -\frac38.
$$
Consequently any energetic advantage over the dimer product is at most $1/60$ per spin. The interval includes equality at its upper end and permits a competing phase below it.

The upper bound is the expectation of the singlet product. For the lower bound, use the rational 19-spin local operator $K$ specified in the coefficient file. The space-group average and even translations reproduce $H-E_D$ exactly. The translated weights add to four in an eight-spin period, giving total weight $N/2$. The integer verifier proves $K+I/30\succeq0$ on every spin sector. Summing these local inequalities gives $H-E_D\succeq-N/60$.

The scalar shift must be added before the rational change of basis. Its matrix on a dimer-basis column of squared norm one or two is respectively $1/30$ or $2/30$. The verifier includes this factor and clears denominators exactly. It checks the complement of the local all-singlet kernel. On that kernel $K$ vanishes and the shift is positive. The complete core of eight singlets has zero coupling to other components, also tested directly in the physical spin basis. As in the unshifted certificate, rotational invariance allows verification in central magnetization. [Coefficients](cell-energy-63.json) · [Verification](energy_floor.py) · [Positive blocks](floor-63.json)

The Hamiltonian is affine in the planar exchange. If the unrestricted certificate gives ground-state energy density −3/8 at $g_0$, the two endpoints also give a bound at every $g_0\le x\le0.63$. The maximum possible decrease per spin is $(x-g_0)/(60(0.63-g_0))$.
