# A single signed trace test and quantitative tails in four dimensions

**Denis Titov · Independent researcher · PC-141 · YM-E2 · Partial result**

## Setting

The [YM-E2 block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E2/) asks for a common positive threshold for the centered stress trace in a specified reconstructed $SU(2)$ phase. The one-vector milestone asks for some nonzero compact real trace test with a positive exponential rate. A requested contribution is a quantitative large-time bound on a normalized continuum correlation.

For the application take the mesh to zero before sending volume to infinity along the prescribed subsequence and use one selected clustering component. Assume the positive-metric Wightman and separated Schwinger properties in [YM-D7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D7/), a unique translation-invariant vacuum line, a Hermitian symmetric covariant conserved stress tensor and its **own** centered trace $\Theta$ with nonzero scalar spectral measure $\rho$ on squared masses. The specified ultraviolet trace asymptotic suffices for nontriviality. Use the reflected adjoint and subtract the vacuum projection. No claim is made here to reconstruct the phase, identify a measurable selection from a mixture, or establish the calibrated ultraviolet behavior. The arguments take place directly in the resulting single phase.

## Results

**I. One compact test.** In this setting the two existence questions have the same answer. For *any* real positive-time compact smooth test with nonzero trace vector, exponential decay at some rate $d>0$, even along an unbounded sequence of times, implies a common positive trace threshold. The numerical rate may decrease. [Part I, (1)–(3)](1-shells.md) determines the loss from the invisible shells, proves a finite certificate and a sign-change bound, and exhibits rate loss for an actual conserved stress tensor. Section 6 characterizes the possible sets of invisible masses, including infinite sets.

**II. Quantitative bound without an assumed gap.** Write $G$ for the trace pair, $P$ for the energy density pair and $B$ for the negative energy density–trace pair with the signs in [Part II](2-tail.md). All are evaluated at temporal separation and zero spatial displacement. For $a>0$,
$$
 \int_a^\infty t^3(t^2-a^2)G(t)\,dt\ \le\ (6/5)a^6P(a).
$$
The coefficient is sharp in the general stress class. The explicit bound (7) yields $G_f(t)/G_f(0)=o(t^{-6})$ for a normalized compact nonnegative bump. Formula (9) treats arbitrary compact signed tests and the exact power loss of their first nonzero Taylor term.

**III. A remaining local comparison.** With $M$ the lower mass edge in this trace channel,
$$
 M=\lim_{a\to\infty}\frac{G(a)}{a B(a)} .
$$
Here $G$ and $B$ are taken at the same separation, without differentiating data. Thus a bound $a_j B(a_j)\le C G(a_j)$ with one finite $C>0$ on any sequence $a_j\to\infty$ would imply $M\ge1/C$. The implication remains valid for a continuous spectral edge. See [Part II, §4](2-tail.md). **There is no proof here of this uniform comparison for the specified phase.**

**IV. Limits of inference.** [Part III](3-resolution.md) constructs a gapless positive conserved tensor model matching the exact leading trace coefficient and any prescribed finite list of separated tensor pairs of a fixed gapped reference. It beats an arbitrary prescribed subexponential envelope, and even $aB/G$ can diverge arbitrarily slowly. This model has no translation charge. [Part IV](4-charge.md) gives a separate finite-data result with actual local translation generators, for arbitrary finite lists of separated connected stress readings, including higher orders. It distinguishes a zero edge without the ultraviolet constraint from arbitrarily small positive edges with that constraint and an assumed gapped base.

## Scientific scope

The estimate is polynomial with a strict little-oh endpoint. The equivalence reduces the number of probes required for a proof of positivity. Neither argument supplies the positive exponent for the physical trace. The trace channel alone need not detect the full Hamiltonian gap. The question in YM-E2 and the overall Yang–Mills existence and mass gap problem remain open here. The comparison examples change the theory and make no claim about the fixed Wilson label set.

See the [source and reproduction notes](README.md) and [internal checks](audit.md).
