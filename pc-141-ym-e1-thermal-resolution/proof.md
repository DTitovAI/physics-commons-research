# Two periods on a selected SU(2) torus

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) · Partial result by Denis Titov

**Question.** Can one bound the full physical transfer gap from above and below using periodic partition functions on the chosen spatial torus, with a guaranteed additive accuracy chosen before seeing the spectrum? This finite-regulator question admits the following bound. It leaves the positivity of the physical lower limit open.

## Result

Take the four-dimensional pure defining SU(2) Wilson theory, shifted probability-Haar convention $e^{-b(1-\operatorname{Tr}U_p/2)}$ per plaquette, $b>0$. Spatial sides are integers at least two with product $V$. For integer time length $n$ write $Z_b(n)$ for the periodic partition function on this spatial torus. Set
$$
 P_n=Z_b(2n)/Z_b(n)^2,\qquad E_n=1-P_n,\qquad
 G(P)=2\,\operatorname{artanh}\sqrt{\max(0,2P-1)} .
$$
Let $m$ be minus the logarithm of the norm of the vacuum-normalized one-step transfer on the vacuum complement. At spacing $a$ choose any even $n\ge2$ satisfying
$$
 n a\epsilon\ \ge\
 64V+\tfrac32\log(1+b)+\log\log(e+b)+13001+4\max(0,\log(1/b)).
$$
Then the physical gap $m/a$ lies in
$$
 \left[\frac{G(P_n)}{na},\ \frac{G(P_n)}{na}+\epsilon\right],
 \qquad \left|\frac{-\log E_n}{na}-\frac m a\right|\le\epsilon .
$$
The lower endpoint is due to [Huai-Ming Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770). The interval above uses the Wilson trace and local excitation estimates proved here. It works with any multiplicities and also when $P_n\le 1/2$. No diagonalization or knowledge of the vacuum eigenvalue enters the measured ratio.

## Proof route

1. [Spectral inequalities and integral identity (1)–(3)](1-readout.md). A large multiplicity can defeat a fixed-period test. A one-step trace bound and a gap upper bound suffice to control the error. A square integral represents the deficit directly.
2. [Trace and partition bounds (4)–(7)](2-trace.md). Keep the four origin holonomies after tree reduction. Their commutators give the logarithmic factor. For the normalized transfer the log trace differs from $\tfrac32\log(1+b)+\log\log(e+b)$ by at most $150V$.
3. [Local excitation (8)](3-local.md). Two gauge-invariant trial states give a volume-independent upper bound on the lattice gap. The bound stays finite at weak coupling.
4. [Physical resolution and ordered lower limits (9)–(10)](4-block.md). Take the mesh to zero before letting the physical sizes increase. A single exponential bound on the integrated deficit at the prescribed lengths would suffice and is necessary up to a change of rate. Its validity on the family is the missing physical estimate.
5. [Fixed-size weak-coupling asymptotic (11)–(12)](5-asymptotic.md). Independently of the gap test, on each fixed periodic four-rectangle with $v$ sites and spanning-tree count $\tau$, the leading term of its partition function as $b\to\infty$ is
$$
 \frac{(2/\pi)^{3(v-1)/2}}{8\pi^2v^{3/2}\tau^3}\,
 b^{-(9v-3)/2}\log b.
$$
In particular a fixed finite collection of fixed-site tests eventually misses any high-purity threshold. The weak-coupling asymptotic has no claimed uniform remainder in $v$. Only the explicit inequalities are used along the varying regulators.

[Internal checks and failure modes](audit.md) · [Comparison and reproduction](README.md) · [Technical record](log.md)
