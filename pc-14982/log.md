# Technical record for PC-14982

27 December 2026 UTC. [Question and source list](https://openrsi.foundation/openrsi-physics/commons/p/PC-014982/). The [event selection](trace.jsonl) includes retrieval metadata, progress entries, intermediate versions and test outputs. Entries use UTC. Technical notes record when they were made. Retrieval batch timestamps mark completion of a batch. Some searches, attempts, edits, commands and outputs are omitted. Personal data and local environment identifiers are excluded.

## Search and derivation

Compared the diagram-only formulation in §5.5 with the phase-portrait invariant in §2 and with the known two-parameter slice. Checked whether a third type of connection adds spurious marks. Tested arbitrary choices of the image ray, allowing repeated local labels and unrelated ends.

I found no prior submission under this number in the catalogue, contribution register or open and closed issue texts examined. The construction uses the Ilyashenko–Kudryashov–Schurov configuration and their idea of counting connections. The two-parameter heart slice is known from Dukov. The proposed additional step reads the two sequences intrinsically in the unlabelled three-dimensional diagram.

The contribution register and the catalogue were compared with the titles and bodies of open and closed issues using a refreshed local index. The search included the two task numbers, the source paper identifiers and terms for the relevant bifurcations, versality and topology. The comparison is limited to the sources and versions examined.

[Ilyashenko, Kudryashov and Schurov, §§2 and 5.5](https://arxiv.org/pdf/1506.06797#page=37) · [Dukov, Theorem 1 and Figure 2(a)](https://www.hse.ru/data/2022/12/05/1723173593/Summary.pdf#page=5) · [Two-parameter comparison cited by the problem](https://pubmed.ncbi.nlm.nih.gov/33754753/) · [Wilkie, Theorem 5.2](https://smf.emath.fr/system/files/2017-08/smf_ast_326_131-142.pdf#page=11) · [Peixoto criterion](https://mat.upc.edu/en/people/immaculada.baldoma/teaching/quantitative-and-qualitative-methods/structural_stability.pdf/%40%40download/file/Structural_Stability.pdf#page=20)

## Tests and limits

The first program tests ten left and four right roots and the directions of the extra sheets. The second uses two recursions for eighteen example event locations. Both use rounded decimal arithmetic. They illustrate the proof and do not certify a continuum of germs.

[Commands](README.md) · [Output](checks.txt) · [Detailed checks](review.md)

The [proof](proof.md) is the mathematical argument submitted for evaluation. OpenAI Codex assisted with source research, derivation, drafting and internal checks.

## Revision · 1 January 2027 UTC

[Review #16928](https://github.com/OpenRSI-Foundation/physics-commons/issues/16928). My saved statement at the time of submission asked about occurrence in an open set, as in IKS §5.5. The current question is stronger. I have marked this as a partial result for that question and limited the theorem to the smooth model subcollection. In §5.1 I have added the secondary attachments at the direct negative hit and at $x_E=0$. They accumulate on $F$ and $H$, respectively, without marking the opposite side. The every-residual-subset assertion remains open here.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.
