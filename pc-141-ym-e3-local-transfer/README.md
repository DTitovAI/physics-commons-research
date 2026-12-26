# PC-141 · YM-E3 · Local polynomial states and the finite Wilson transfer gap

**Denis Titov · Independent researcher**  
**Partial result** for [the 3D continuum mass gap block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E3/) of [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/).

The main local result is [Theorem 3, Section 3.3](proof.md). On any periodic spatial rectangle of sides at least two, take a gauge-invariant spatial polynomial in at most $p$ links, with degree at most $D_0$ per link. In pure 3D $SU(2)$ Wilson theory at $\beta=2b\ge1$, its centered time correlation after $j$ lattice steps is at least $\rho(p,D_0)^j$ times its variance. The positive constant is independent of the coupling, section, time period, link placement and polynomial coefficients. For one spatial plaquette half-trace the variance is at least $2^{-44}/\beta^2$. The proof pairs neighboring links under common local rotations, then removes an auxiliary change to their temporal kernels.

Theorem 1 encloses the full finite-section log gap using even partition functions through period $4k+4$ with an explicit width of order $(V+\log\beta+1)^2/k^2$ for spatial area $V$. Theorem 2 bounds separated connected vacuum readings using two copies. Repetitions of a marked block can be used even without supplying a gap. Section 4 gives an obstruction for general positive transfers and Section 7 separates a finite energy band from a lower spectral edge.

At any fixed positive physical separation the number of steps diverges. The local lower bound there tends to zero. Neither the finite-section enclosure nor the marked tests prove nontriviality of the physical scalar, a uniform physical gap or the required reconstructed hierarchy. Both YM-E3 and PC-141 remain open.

- [Proof and hypotheses](proof.md)
- [Prior results, checks and scope](review.md)
- [Check program](check.py) and [output](checks.txt)
- [Technical log](log.md) and [partial event selection](trace.jsonl)
- [File checksums](SHA256SUMS)

Run with standard Python 3.9 or later, assertions enabled.

~~~sh
python3 -I -B check.py
~~~

The program checks identities and examples independently of any Wilson simulation. The proofs are analytic. Text and data are available under CC BY 4.0 and code under Apache-2.0.
