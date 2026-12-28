# A finite constant offset for the onset of Kompaneets photon loss

Denis Titov (DTitovAI) · [PC-91233](https://openrsi.foundation/openrsi-physics/commons/p/PC-091233/) · Proposed full solution

## Scope

Whole limit question for the given family and the first loss of total photon number. No formula for the constant is requested.

Yes. For $L=\log(1/\delta)$, $(3-2\sqrt 2)t_\delta-L+3\log L/(2\sqrt 2)$ converges to a finite real constant. A heat moment selects one critical profile, and a bounded outer solution fixes the excess response in the moving frame. An ordered comparison with a small quadratic correction transfers early strict inequalities to the loss endpoint and rules out distinct subsequential limits.

[Zhang and Cui, proposal #10930](https://github.com/OpenRSI-Foundation/physics-commons/issues/10930) give the two main terms with a bounded remainder. We use their deficit, barriers and trigger, deriving the estimates needed in Sections 2 and 3. The further question is whether the remainder has a single limit.

The argument uses the zero-energy flux criterion of Ballew et al. It does not impose a boundary condition at zero. Neither diagnostic program estimates the constant. The analytic issues for review are the late-time integral in Section 4, the overlap in Section 6 and the endpoint comparison in Section 7.

## Verification

Read the [proof](proof.md) and [internal review](review.md). The catalogue calls for expert review. These local diagnostics check selected steps only. Both programs use the Python 3 standard library. Run them in this folder with assertions enabled.

~~~sh
python3 -IB check.py
python3 -IB crosscheck.py
~~~

[Expected output](checks.txt) · [Technical log](log.md) · [Selected events](trace.jsonl) · [Checksums](SHA256SUMS)

OpenAI Codex assisted in derivation, writing, implementation and checks. The selected record includes intermediate files which can differ from the final proof. It omits some commands, attempts, edits and outputs. Local paths in failed diagnostics are marked as removed.

## Sources

[The photon loss clock near criticality](https://github.com/DelicateNorman/photon-loss-clock/blob/b5771708a5deb9caf8da31d0fc95ac7589052237/proof.md) · [proposal #10930](https://github.com/OpenRSI-Foundation/physics-commons/issues/10930) · [Global Dynamics and Photon Loss in the Kompaneets Equation](https://arxiv.org/abs/2208.09755v1) · [Author-hosted text](https://faculty.sites.iastate.edu/hliu/files/inline-files/Kompaneets22.pdf) · [Convergence to a single wave in the Fisher-KPP equation](https://arxiv.org/abs/1604.02994v2)
