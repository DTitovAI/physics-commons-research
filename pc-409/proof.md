# Two edge windows, a finite-strip minigap and a bandwidth obstruction

Work in the specified lossless 12-row kagome strip with hopping unit $t$, Bogoliubov coupling $4t$, coherent site phases and boundary pump prescribed in PC-409. Frequency below is in units $t/\hbar$, and $p$ is horizontal Bloch momentum in turns. The parent experiment and the bulk line gap have different meanings. The model and its bulk chiral-edge picture come from Bardyn et al. [Paper and supplement](https://authors.library.caltech.edu/records/hswq2-ff384)

## Two disconnected windows of certified edge dispersion

The official checker proves that the twelfth positive strip band (zero-based index 11) traverses all of $[3.000040,3.376320]$ on each of two momentum intervals, with opposite slopes. It increases on $[0.557505,0.651102]$ along the lower edge, and decreases on $[0.655446,0.719189]$ along the upper edge. The certified edge weights are at least $0.522793$ and $0.500161$, respectively. This gives **376,280 frequency ticks**, from an initial record of zero. A second certificate, on band index 12, yields the window $[3.419500,3.623350]$ with weights at least $0.500917$ and $0.503244$, respectively. Both results cover the continuous traces, including their endpoints. [Primary certificate and verdict](check_output.txt) · [Supplementary certificate](supplemental/upper-window/certificate.json) · [Supplementary verdict](supplemental/upper-window-output.json)

## Global finite-strip gap

Denote the particle-hole Hessian by $H(p)$, the signature matrix by $J$ and the positive frequencies of $JH$ in increasing order by $E_1,\ldots,E_{36}$. For $E>0$, the negative inertia of $M=H(p)-EJ$ counts positive strip frequencies below $E$. Indeed $H\succ0$ in this strip, and congruence by $H^{-1/2}$ reduces the pencil to $I-EH^{-1/2}JH^{-1/2}$. The eigenvalues of $H^{-1/2}JH^{-1/2}$ are the reciprocals of those of $JH$ by similarity and inversion. Positivity of $H$ follows from the triangle decomposition with zero extension across the cut given in the task.

For an interval of momenta of length $h$ centered at $p_0$, the operator norm variation of the pencil is at most $5h$. Each variable hopping is proportional to $e^{\pm i\pi p}$ or $e^{\pm2i\pi p}$. The largest absolute row sum of its derivative is at most $3\pi<10$; the same estimate bounds the spectral norm by Hermiticity. If the two shifted center matrices $M(p_0)\pm5hI$ have equal certified inertia and no zero pivots, eigenvalue monotonicity gives exactly that inertia throughout the closed momentum interval, with invertibility at every point.

The independent verifier computes irreducible dyadic subdivisions and uses banded scalar Hermitian $LDL^*$ elimination. No pivot may contain zero. A diagonal update takes the real value $-|x|^2/d$ and each remaining upper-triangular entry receives $-\bar x y/d$. The original interleaved strip has half bandwidth 8 and elimination preserves it. All evaluations of phases, square roots and pivots are outward complex balls at 256 bits. The code checks the two frequency lines on all of $[0,1]$ and adds two witness momenta:
$$
 3.380083<\max_p E_{12}(p)<3.380084,\qquad
 3.412597<\min_p E_{13}(p)<3.412598 .
$$
Both uniform lines have inertia 12. At $p=0.653381$ the lower witness $E=3.380083$ has inertia 11, and at $p=0.654296$ the upper witness $E=3.412598$ has inertia 13. In particular the closed interval $[3.380084,3.412597]$ has no positive strip eigenfrequency at any momentum, although it lies inside the bulk gap. The finite-strip gap has width between $0.032513$ and $0.032515$. [Rational witness values and coverage](strip_gap.json) · [Proof program](gap.py)

## Localization places a stronger upper bound on every allowable common window

At $E_b=3.376390$ every normalized strip eigenvector with that frequency has weight strictly below $1/2$ on the upper two rows. For each closed momentum interval, first try the two shifted inertia tests with a common index as above. When the line cannot be excluded, bound the upper-row weight of any null vector uniformly.

Let $M_0=H(p_0)-E_bJ$. Choose $s>0$ by a floating estimate and use certified inertia to verify exactly one eigenvalue of $M_0$ in $(-s,s)$, neither endpoint being in its spectrum. Let $L$ be that one-dimensional eigenspace. Every normalized null vector $u$ of $M(p)$ on a cell with $\|M(p)-M_0\|\le d$ satisfies $\|(I-P_L)u\|\le d/s$ by the spectral theorem. Choose a normalized dyadic trial vector $v$ (normalizing its exact dyadic components in ball arithmetic), a real $\lambda$ in $(-s,s)$ and bound the residual $\epsilon=\|(M_0-\lambda I)v\|$. The same theorem yields $\|(I-P_L)v\|\le\epsilon/(s-|\lambda|)$. For any orthogonal projection $U$ onto rows, two rank-one projectors differ in expectation of $U$ by at most the sine of their angle; this follows by diagonalizing their traceless difference, with eigenvalues $\pm\sin\theta$. By comparing each vector to $L$,
$$ u^\dagger Uu\le v^\dagger Uv+d/s+\epsilon/(s-|\lambda|). $$
All quantities on the right are certified. The final cover uses 92 inertia intervals and 11 intervals with weight bounds, whose maximum is below $0.499999620$. [Localization certificate](localization.json) · [Independent verifier](localization.py)

Consequently an accepted common window cannot contain $3.376390$. Its integer endpoints must be strictly inside the bulk gap $(3,(\sqrt{105}-3)/2)$. Below the barrier its largest possible integer width is $3376389-3000001=376388$, and above it the available width is smaller. The primary certificate is **within 108 ticks of the absolute optimum** across all choices of band, directions satisfying the rules and admissible momentum intervals. The minigap and the weight obstruction are different: the lower barrier already fails the upper-row weight condition at an energy below the interval without any spectrum. The bulk gap and the induced coherent pump remain intact in this finite-size comparison.

These are spectral statements for the specified 12-row termination. A semiconductor measurement, robustness to disorder and optical coupling to the edge modes require separate evidence.
