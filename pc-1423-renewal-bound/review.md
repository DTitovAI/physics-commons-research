# Scope and attempts to break the probability scaling

## Relationship to exact return

The [source question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1423) concerns exact catalytic activation. [Campbell and Browne](https://arxiv.org/abs/0908.0836) and [Bound magic in multi-qubit systems](https://arxiv.org/abs/2611.34872) provide background. [Issue 378](https://github.com/OpenRSI-Foundation/physics-commons/issues/378) treated exact product return on every recorded branch and a finite-copy comparison. Here flags and remaining systems can be correlated arbitrarily with the supplied register at the end.

[Ao, Philip and Streltsov](https://arxiv.org/abs/2611.06573) give a general exact correlated-catalytic equivalence. [Yu Luo, supplement around (S19)](https://arxiv.org/abs/2611.41046) discusses unconditional exact marginal return and explicitly distinguishes approximate return. The stock shift belongs to the broader embezzlement mechanism surveyed by [Datta et al., Section VII](https://arxiv.org/abs/2207.05694). We claim neither a new qualitative cancellation principle nor a new general embezzlement method. The target here is matching return-error order at fixed gain for all success scales in the stabilizer model. I found no matching marginal estimate in the sources and submissions checked.

## Internal review

* **Rare-event conditioning.** Replacing the averaged marginal by an independent register on every branch can be wrong even when the marginal is exact. A classical record correlated with the maximally mixed register gives an immediate example of different joint and marginal errors. The comparison input in Section 2 is the averaged post-success register. The proof never replaces individual conditioned registers.
* **Dead ends.** With nonzero probability of never succeeding, the norm of $A^L\eta$ can remain bounded below. Only the trace lost in one additional step, $t_L$, is used. In particular the failure sector in the signed telescoping identity cannot be omitted.
* **Unphysical intermediate matrix.** The input $(I-A)\eta$ can be indefinite. Telescope linearly first. Trace contraction is applied to $\eta'-\eta$, a Hermitian difference of states.
* **Possible interference between rounds.** Outcomes can change all subsequent conditional states. Unconditional evolution is contractive because later operations ignore earlier scores. The comparison experiment on $I/2^m$ uses conditional expectations for an entirely different reason. Every tested prefix with fixed previous measurement choices is an ordinary postselection.
* **An alternative check.** One may also telescope a sum of first-hit probabilities separately for each output effect and for the terminal flag. This yields the same signed identity tested against an arbitrary effect. The finite-dimensional maps need no inverses even if the failure map has eigenvalue one.
* **Norm and quantifiers.** Keeping a failure flag without controlling the register on failures is insufficient. At $m=1$ the example costs $p/2$. Its success-conditional error is $1/2$, so an assertion of the same upper bound for the worst branch would be false. The scaling in the paper fixes the gain as $m,p$ vary. Joint optimization of the gain dependence remains open.

The [official task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) targets the exact impossibility in Lean. There is no full formalization here. The separate additive calculation uses no quantum assumptions and therefore cannot establish the quantum claim by itself.
