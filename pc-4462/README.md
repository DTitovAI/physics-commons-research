# Equal forces and gaps, opposite blocking outcomes in shifted sphere packings

Denis Titov · DTitovAI · partial result · [PC-4462 · Localized buckling in shifted sphere packings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4462)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

For a regular four-contact release I derive a reflected return with a signed, pairwise hit test. Two rational seven-particle Mari–Kurchan examples have identical active data and every scalar gap in common. One trajectory is blocked and the other reaches a denser state. Under explicit force-count, finite-size gap and response bounds, a window of weak openings cannot be blocked in the bulk. If only a tight number may escape, almost all regular candidates in that window need incident blockers. With the exponents in the question, bounded response and force scale $N^{-0.90}$, the assumed count grows at least as $N^{0.10}$ while the expected count of eligible bulk gaps is $O(N^{-0.0566})$.

The product formula for unused shifts is for a specified reference law. Compression can reweight this law. A floating-point diagnostic on 144 sequential LP trials found 16 returns and 52 hits, including 27 local hits. The test left 76 trials undecided. The actual asymptotic selection mechanism for the reported MK preparation remains unresolved. The comparison with near-FCC is qualitative.

## Prior work

No earlier submission for PC-4462 was found in the comparison. Related results include [#12743](https://github.com/OpenRSI-Foundation/physics-commons/issues/12743) on contact-opening coefficients and localization, and [#14954](https://github.com/OpenRSI-Foundation/physics-commons/issues/14954) on the splitting of buckler-adjacent and bulk gap statistics. The present criterion tests the first collision along a particular nonlinear opening.

[Charbonneau et al.](https://arxiv.org/abs/2011.10899) · [Lerner, Düring and Wyart](https://arxiv.org/abs/1302.3990) · [Wyart](https://arxiv.org/abs/1202.0259) · [related PC-1873 analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/7da98b4cec14eca460435e61a295c6ea8e6e974a/PC-001873/README.md) · [related PC-4463 analysis](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-004463/README.md)

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer. Compare the [output](check.txt). The [program](check.py) uses no network access. The exact check uses standard-library rational arithmetic to verify the contact matrix, positive equilibrium, contraction and opposite outcomes. For the separate [preparation diagnostic](probe.py), run `python3 probe.py` with NumPy 2.3.5 and SciPy 1.16.3 on Python 3.12. See the [recorded run](probe.txt). The LP path can vary by solver version and machine. Numerical counts are illustrative. The problem is marked for expert verification. There is no official automated checker.
