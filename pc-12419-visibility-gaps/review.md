# Comparison and internal review

We use depolarization of every effect, as in [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419). Compatibility means a single positive parent with all prescribed marginals. This is a partial result. It does not identify all sharp thresholds or minimizing families.

## Prior results and scope

[Bavaresco et al.](https://arxiv.org/abs/1704.02994), [Designolle, Farkas and Kaniewski](https://arxiv.org/abs/1906.00448) and [Designolle](https://arxiv.org/abs/2509.10381) give context for the noise model, extremal measurements and finite optimization. The universal qubit value $1/2$ is known from [Renner](https://arxiv.org/abs/2309.12290) and [Zhang and Chitambar](https://arxiv.org/abs/2309.09960). See also [Chitambar and Zhang](https://arxiv.org/abs/2610.06642) for the channel and projective geometry perspective. We give a self-contained projective support formula and use that geometry in a quantitative reduction.

* [Qingyun Qian, #2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963) gives [strict finite qubit bounds and an algebraic characterization](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-012419-incompatibility/proof.md).
* [Xinglang Zhang and Zhiqing Cui, #3273](https://github.com/OpenRSI-Foundation/physics-commons/issues/3273) obtain [a gap of at least $1/(16(3k^2-5k+3)-2)$](https://github.com/DelicateNorman/pc-12419-octants/blob/05f3235d38abac91904ce74e0e7dd6d53fbaacd9/submission/proof.md) and a separate four-setting result. We retain their stronger estimates when applicable. A lower bound on the guarantee supplies no matching upper construction.
* The new main steps are the comparison of the two qubit gaps up to constants, followed by a sign correlation and even-moment estimate supplying an inverse three-halves guarantee. The [higher-dimensional result](dimensions.md) is separate. It proves a strictly positive quantitative gap over the true all-settings limit even without its numerical value. The related [#3139](https://github.com/OpenRSI-Foundation/physics-commons/issues/3139) concerns loss and a different question.

## Checks on the qubit argument

The scalar biases in the dual tests are allowed. Only the binary projector calculation removes biases by Bloch inversion, which acts on individual positive effects. An active zero radius can be kept by itself. This may remove a whole setting from a witness but cannot create strict separation from the zero witness. For nonzero radii, the lower bound by the minimum radius is made after integration over each polar cell. Doing it pointwise would fail at negative payoffs. The mean absolute difference estimate uses two independent draws from a balancing law, with a factor of one half for the range.

In extracting the antipodal pair we use the actual visibility, so an error from replacing the radius twice is avoided. Strict separation gives $(x-t)(1-16t)<162(1/2+x)t$ when $x>t$. Expanding leaves a negative quadratic remainder in the upper estimate for $x$. No division by $1-16t$ is required.

The first implementation reversed the sign of the finite series correction to $1/k$. The corrected test brackets $\pi$ in both directions and squares only positive quantities. It certifies the changeover against the stated formula for $5\le k\le512$, including the narrow margin at 28. The proof handles the unbounded tail analytically. No decimal controls the result.

## Checks on the dimension extension

At the limiting visibility the argument uses finite rotated families and uniform approximation on the compact space of pure states. It never assumes the existence of a universal optimal parent. Restricting a strict witness to the active effects of each extreme optimizer keeps its noisy value while possibly reducing the parent value. The common shift of dual tests cancels between the two sides because the effects of each setting sum to the identity. Shifting a negative-trace upper bound to trace zero increases its slack.

The largest kernel slack gives the desired mean contribution even when another label has zero slack. Coincident tests are tied in a fixed order. A constant nonzero difference never switches. For a nonconstant difference the reciprocal conditional interval length is integrable, including $d=2$ where the sum of the two extremal weights is one. The rotated point has a Haar marginal by joint invariance. Independence of the two points is neither assumed nor needed. Discarding all bad points loses at most $q_d/4$ of the mean selected trace since $L\le1$.

The included numerical controls test examples. They do not certify an optimal rate or constitute an independent review. Please check the antipodal comparison and the uniformity of the rotation argument in the number of outcomes.
