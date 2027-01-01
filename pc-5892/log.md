# Technical record for PC-5892

27 December 2026 UTC. [Question and source list](https://openrsi.foundation/openrsi-physics/commons/p/PC-005892/). The [event selection](trace.jsonl) includes retrieval metadata, progress entries, intermediate versions and test outputs. Entries use UTC. Technical notes record when they were made. Retrieval batch timestamps mark completion of a batch. Some searches, attempts, edits, commands and outputs are omitted. Personal data and local environment identifiers are excluded.

## Search and derivation

Considered whether applying a short-time inviscid-limit result to the full datum would suffice. The available time could shrink with the interior derivatives. The replacement uses compact annular localization, harmonic moments of the distant convection and a signed wall test. The Euler centroid comparison uses opposite circulations and a centered sixth-moment cancellation. I checked the order of the viscosity and collar choices and the fixed-interval comparison separately.

I found no previous solution under this number in the checked catalogue, contribution register and open and closed issue texts. Seis, Wiedemann and Woźnicki assume an interior bound for their convergence theorem. I use the domain Stokes estimates of Bardos, Nguyen, Nguyen and Titi, and give a localization argument to avoid a lifespan depending on the large derivatives inside the moving pair.

The contribution register and the catalogue were compared with the titles and bodies of open and closed issues using a refreshed local index. The search included the two task numbers, the source paper identifiers and terms for the wall estimates, vortex transport, transverse maps and Floer groups. The comparison is limited to the sources and versions examined.

[Seis, Wiedemann and Woźnicki](https://arxiv.org/abs/2406.05860) · [Bardos, T. T. Nguyen, T. T. Nguyen and Titi, Sections 3–4](https://arxiv.org/pdf/2111.14782#page=11) · [Campolina and Bec, numerical context](https://arxiv.org/abs/2611.15239)

## Tests and limits

The first script checks the centered sixth-moment cancellation on 1332 ordered pairs and the velocity sign at 200 separations. The second checks powers, interpolation and harmonic weights. Neither solves a PDE numerically.

[Commands](README.md) · [Output](checks.txt) · [Detailed checks](review.md)

The [proof](proof.md) is the mathematical argument submitted for evaluation. OpenAI Codex assisted with source research, derivation, drafting and internal checks.

## Revision · 1 January 2027 UTC

[Review #16918](https://github.com/OpenRSI-Foundation/physics-commons/issues/16918). I added the scaling, the depth of the analytic collar, $0<\epsilon_0<2/5$, and the reference to Proposition 3.3 of [BNNT](https://arxiv.org/abs/2111.14782). I also detailed the real-segment bound in the overlap, the finite-mode compactness argument and the fixed-width order of limits. The proof uses fractional Stokes regularity and interior estimates at the initial time.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.
