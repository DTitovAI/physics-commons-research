# PC-5625 · Coupled planes at prime-square exponent

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5625) · [Proof and Hamiltonian](proof.md) · [Verification output](verification.txt)

**Partial result.** Let the fusion exponent be $p^2$. Inside the subgroup killed by $p$, take the elements having zero mutual pairing with that entire subgroup. If these elements have zero spin, the coupled part admits the local commuting-projector construction (2). This spin condition is automatic for odd primes. The complementary part reduces to independent 2D layers by the prime-order theorem of [1].

The coupled realization is unconditional. It covers the whole input when the subgroup killed by $p$ pairs trivially with itself and has vanishing spin. For a nonempty residual layer the reduction requires a physical realization of its finite metric group. There is no assumption that every such layer is a commuting-projector phase.

One example has the fusion relation $p s_j=k_{j-1}+k_{j+1}$. A quotient preserved by finite grouping distinguishes it from any stack of independent layers. The proof computes the point charges from local defects on the infinite lattice, including the full spin and exchange sign.

## Replay

Run **python3 -I verify.py** from this directory using Python 3.9 or later with assertions enabled. No dependencies, randomness or downloads are needed. Compare with [verification.txt](verification.txt). The integer tests check five finite periodic systems, including a nonsymmetric two-flavor coupling. They check all fusion pairs on two small transverse quotients. They provide regression tests for the mathematical argument. The project lists expert review for this task.

The [log](log.md) and [selected technical record](trace/README.md) document the work.

## Sources

- [1] E. Wickenden, W. Shirley, A. Beaudry and M. Hermele, [Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders](https://arxiv.org/abs/2506.21773), especially §§7, 9 and 10. The prime-order result and formulation of the conjecture.
- [2] T. D. Ellison et al., [Pauli stabilizer models of twisted quantum doubles](https://arxiv.org/abs/2112.11394). The two-dimensional condensation construction.
- [3] W. Shirley, K. Slagle and X. Chen, [Twisted foliated fracton phases](https://arxiv.org/abs/1907.09048), §III and Appendix. Prior coupled-layer models.
- C.-H. Lin and M. Levin, [Generalizations and limitations of string-net models](https://arxiv.org/abs/1402.4081), Eqs. (92)–(95). Comparison with finite Abelian gauge-theory statistics.

Denis Titov · Independent researcher · AI-assisted work with OpenAI Codex (GPT-6).
