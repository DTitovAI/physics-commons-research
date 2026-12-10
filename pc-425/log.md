# PC-425 research and verification log

December 10, 2026

- Compared the public problem, its reference configuration and the available public submission by Jacob Damböck. That submission concerns propagating waves, force separation and multipole corrections. The scoped benchmark fixes the incidence angle of the two evanescent waves. [Marqués et al.](https://link.springer.com/article/10.1140/epjp/s13360-021-01138-z) · [Prior contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/114)
- Optimized the magnetic-node construction over the opening angle and explored configurations with nonzero magnetic field. The pointwise magnetic-node envelope can be too small for a branch near opposite directions, so a single pointwise comparison over all angles does not suffice. Splitting at squared half-angle cosine $1/16$ gives a uniform small-angle-cosine bound of 2 and an envelope that dominates the other branch on the remaining interval.
- Checked the field reduction symbolically and certified each polynomial sign over two angular intervals and two ranges of $|\lambda|^2$. Rational bisection then isolates the global optimum. An exactly normalized rational direction gives an admissible witness within $10^{-13}$ of it. [Proof](proof.md) · [Arithmetic results](verification.json)
- The project checker evaluated this construction against its fixed reference, verified the exact cancellations and returned L3. [Checker output](check_output.txt) · [Command transcript](trace/verification.jsonl) · [Selected source and verification tool events](trace/tools.jsonl)
