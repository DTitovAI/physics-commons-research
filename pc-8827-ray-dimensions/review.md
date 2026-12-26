# Internal review of PC-8827

**Failure mechanism.** A telescoping factor bounded together with its inverse would leave all these box dimensions equal to two. The example instead has an unbounded integrable factor with bounded local ratios. The bound on the inverse branch near the cycle ensures that a remote preimage cannot be assigned arbitrarily high retention. The two endpoints are tested in separate laws to avoid multiplying two unbounded random factors.

**Attempts to break the argument.**

* The total intensity must have a physical-time rate. Starting exactly at a collision is singular relative to the flow. The thin initial slab in §3 plus the shifted age test removes that problem. For bounded measurable collision tests one only has to control a jump, since the underlying collision label otherwise stays fixed.
* The terminal density could concentrate in the long-time limit, invalidating truncation. The count of candidate inverse images in a fixed time band is uniformly bounded. Formula (4) controls the entire tail for every observation time.
* Simply reversing the sign could violate the opening constraint. The perfectly reflecting arc and its immediate successor are away from the peaks. The bounded correction on that arc has the same sign for both choices.
* Oscillations in the radial density could be hidden by mass at much smaller scales. The square-root deficit makes the entire inner mass cost at most a polynomial factor relative to the first shell. The running maximum includes all preceding shells. Quadratically increasing log scales allow that maximum divided by the scale to return to zero.
* At orders below one a spike of this kind cannot defeat the background. The dimension is two there for both examples. No failure at these orders is claimed.
* The general formula uses the full transport and therefore carries more data than the single-ray formula. Changing the order of the two limits is unjustified.

**Reproduction.** [check.py](check.py) uses a finite weighted orbit for the telescoping and preimage count identities only. Its first draft used a test arc shifted one index relative to the flat pair of weights. The corrected fixture places the arc over the two successive unit values. The shell and local multiplier tests are finite consistency checks. All claims on actual billiards rely on the proof. The example allows bounded measurable angle-dependent retention. It leaves open more restrictive optical models.
