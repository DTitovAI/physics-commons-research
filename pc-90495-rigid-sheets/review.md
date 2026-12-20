# Scope and internal checks

The precise target in [Zhang and Cui's proposal 3728](https://github.com/OpenRSI-Foundation/physics-commons/issues/3728) is a unit upper bound on **limsup** injected charge divided by time for every locally finite admissible train. A rate larger than one over a short interval cannot decide this question. The result is partial.

## Comparison

* [Sungwoo Kang, p. 4](https://zenodo.org/records/24810603/files/child_main.pdf#page=4) distinguishes rigid sheets from the fluid theorem. The counterexample there concerns the stronger transient comparison. [Griswold, Fisch and Wurtele](https://w3.pppl.gov/~fisch/fischpapers/2012/Griswold.amended.POP12.pdf) discuss the importance of preventing field reversal.
* [Xinglang Zhang and Zhiqing Cui, fixed note d1a25207](https://github.com/DelicateNorman/rigid-sheet-diode/blob/d1a252072ec1ee0c82a8bfcd69df4a02bfb632a5/proof.md), §§4–10, supply the maximum-voltage comparison, label convention, line test, unrestricted 1.177031 bound and equal-charge examples. They also prove rate one when the charges tend to zero, are comparable within the stated 97% condition, or are all at least 0.46. The present small-charge result includes arbitrary alternations of positive charge sizes up to 0.05 and adds a cumulative cubic penalty. It does not subsume their large-charge or general comparable-charge regimes. The unrestricted estimate applies simultaneously to all sizes.
* We found no matching earlier solution in the project search at comparison time. This is a comparison with the material consulted, with no claim of exhaustive priority.

## Attempts to break the proof

1. A cut through a sheet adds a positive term. With charge $k$ retained out of $h$, its contribution beyond the integral of the linear label force is $3k(h-k)$. All actual upper cuts are endpoints, so this term never vanishes by an assumption about divisibility.
2. The artificial comparison extends into the past only for nonnegative integrands. In §4 the loss uses the left-endpoint remainder **of B**. Taking a remainder of the actual field and replacing the field arbitrarily would fail at jumps. The maximization in (4) avoids that replacement. The clock derivative is positive. The strict inequality is needed for the continuous barrier $B$, whereas the lower comparison $W$ is merely measurable.
3. In (6), an incipient sheet can start when the right field is exactly zero. The strict upper tests on the preceding prefix exclude every start earlier than the permitted time even in this case. At a tie $y-1$ is taken in the cell to its right. Open pulse endpoints are checked with the lower threshold. The excess term subtracted for the old prefix integrates to $3\int_d^y(y-v)(v-d)^2\,dv=(y-d)^4/4$ for $d\le y$.
4. The exact certificate covers whole parameter intervals. As a separate diagnostic, a piecewise polynomial antiderivative check of the convolution at 12 points passed. Removing its history term fails at 1.50. Another 2,772 rational samples tested the clipping and pulse boundaries. The plain line fails at maximum scaled charge. These controls do not replace the complete certificate.
5. Rescaling the time in the same direction as the charge would give the wrong factor. With $\tau=t/\sqrt{\alpha}$, $d^2x/d\tau^2=\alpha\,d^2x/dt^2$. Thus $Q_{\rm scaled}(\tau)/\tau=\alpha^{3/2}Q(t)/t$.

The mathematical steps and the coding were internally checked. No independent expert assessment or formal verification of the proof is asserted.
