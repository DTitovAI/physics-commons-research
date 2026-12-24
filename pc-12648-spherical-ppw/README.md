# PC-12648 · Eight holes beat the cap on the three-sphere at fixed first Dirichlet eigenvalue, with sharp first-order asymptotics in every dimension

**Proposed full solution.** Does the geodesic cap maximize the second eigenvalue for every connected open domain on the round sphere with the same positive first eigenvalue? The issue is the whole-sphere extension beyond the known hemisphere result.

No. Remove the eight closed geodesic balls of radius $1/1000$ at the signed coordinate vectors of the unit $S^3$. For the remaining smooth connected domain $\Omega$, put $a=\lambda_1(\Omega)$ and take the cap $B_a$ with precisely this first eigenvalue. Sections 2 and 3 give $0<a<13/1000$ and
$$
\lambda_2(B_a)<3+200a^3<3+a/7\le\lambda_2(\Omega).
$$
The lower estimate averages a mean-zero function times its linear projection over the symmetries of the punctured domain. On the cap a transverse coordinate suppresses the cutoff cost at the missing pole.

For each fixed $n\ge2$, the supremum at first eigenvalue $a$ is $n+a+o(a)$ as $a\downarrow0$. Removing equal small balls at all signed coordinate poles attains this expansion, whereas the matched cap has $\lambda_2=n+o(a)$.

The explicit reversal answers the full comparison question. The hemisphere theorem remains valid. The asymptotic statement leaves the exact optimal shape at a general prescribed first eigenvalue open.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks the strict rational inequalities for the fixed example and tests the group averages on 384 signed permutations. A larger-radius control falls outside this sufficient estimate. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-12648](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12648) · [Ashbaugh and Benguria, Theorem 1.1 and discussion](https://arxiv.org/pdf/math/0008088#page=4) · [Isoperimetric inequalities for eigenvalues, Section 6](https://link.springer.com/article/10.1007/s13373-011-0017-0) · [Chen and Yang, separate Euclidean question](https://arxiv.org/abs/2612.32641)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
