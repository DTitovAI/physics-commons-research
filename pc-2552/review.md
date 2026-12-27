# Internal checks and disproof attempts for PC-2552

[Main argument](proof.md) · [outputs](checks.txt) · These checks were performed in the same research workflow. They do not provide an outside assessment.

## 1. Can the interaction prevent the collision?

A counterexample for one weak bath would leave the existential quantifier essentially untouched. In S a fixed arbitrarily large interaction enters through the local product norm in (4). Flight over the whole fixed spatial range costs $1/P$ times the integral of $|1-2s|^{-1/2}$. Even a large fixed constant disappears. The calculation would fail with a product norm growing like $P$. Likewise F takes the cutoff in the interaction tail **after** the high-speed limit. Uniformity over a changing bath is unavailable.

It would be incorrect to use a uniform supremum through the focus, or a square of the singular upper bound in time. The proof only integrates the first power. A simultaneous focus in two coordinates would lose this integrability. A single transverse direction suffices and is occupied.

## 2. Does convergence in norm control the force?

No. For example, multiplying a nonzero smooth wave locally by $1+P^{-4}\sin(P^3x_1)$ gives small errors even in scaled first derivatives and can change the scaled third derivative by order $P^2$. The polynomial argument does not discard the higher derivatives. It bounds the measure of the ratios for which their terms cancel the cubic. Equation (8) concerns the error in the wave itself and does not divide by the wave near a node.

A useful separate check takes two plane waves with ratio of moduli $r$ and relative phase $\theta=\arg z-2Px_1$. Write $n=1+r^2+2r\cos\theta$. The current is $P(1-r^2)$, and the Helmholtz equation gives
$$
 P^{-2}\Delta\sqrt n/\sqrt n=-1+(1-r^2)^2/n^2.
$$
The scaled gradient in the first direction is $-8r(1-r^2)^2\sin\theta/n^3$. At equal amplitudes it is zero off nodes despite interference. This is a failure control, and explains why a single symmetric superposition would be a poor argument.

## 3. Do the averaging and time choices change the experiment?

The initial supports are disjoint, so the clock is independent of both parameters of $z$. At each point the amplitude transform is different, but the integral over the original annulus is bounded there before integrating over the configuration. The estimate is weighted by the actual density in (12). At $s=1+o(1)$ convergence in measure is used on bounded patches of positive limiting amplitude. No lower bound on the bath density at infinity is assumed. The bad mass tends to zero, with no asserted rate. Summing only (13) gives one fixed admissible ratio for the sequence. Annulus-null exceptional sets may depend on the fixed environment.

The observation is at fixed **scaled** time. The isolated focus is reached before that time for large $P$, and overlapping amplitudes persist on a fixed scaled interval. The interval assertion is for almost every fixed time. It does not control a supremum along individual paths.

## 4. Domain and observable checks

In S the estimate on the graph norm does not require the spectrum to be bounded below. In F differentiating the exact solution as an operator-domain vector would be unjustified. Differentiation of a form pairing and conservation of the shifted form norm suffice. In §7 only weak convergence of demodulated scaled gradients is available. Multiplication by a strongly converging undifferentiated factor gives the needed distributional information, but does not give probability approaching one.

A conditional spatial force alone cannot be identified with the full joint quantum force. Section 8 accounts for the extra coordinates using mass-scaled derivatives and projects on the first particle component. At the limiting normalized gradient difference the cubic along $1+i$ is $-32$. Dividing by $(\sqrt2)^3$ gives $-8\sqrt2$. The added classical force at a **fixed configuration** is weight-independent. Its sampled distribution can still depend on the weight.

The assertion is a negative result for the specified families. A fixed interaction outside all the domain hypotheses is not ruled out by this proof. The same applies to dynamics with repeated externally scheduled interventions. There is no inference that decoherence never works, or that path displacement must grow when acceleration is large.

## 5. Reproducibility

[check.py](check.py) differentiates the density directly with rational real and imaginary parts. It checks the scaled identity at 480 jets and isolates the cubic by exact finite differences in 96 families, with an extra 12 checks on the first component with bath indices and a large added constant. [crosscheck.py](crosscheck.py) uses direct quadrature with a Gaussian in place of the compact factor, checks phases on either side of the caustic, and compares the density formula with the plane-wave current identity. The stable evaluation $n=(1-r)^2+4r\cos^2(\theta/2)$ avoids loss of precision near equal-amplitude nodes. The Gaussian diagnostic does not supply the compact support used in the proof. The numerical checks cannot verify an infinite-dimensional domain assumption or the general theorem.

