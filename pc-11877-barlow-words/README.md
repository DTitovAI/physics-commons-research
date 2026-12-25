# PC-11877 · Strictly jammed deletions with limiting half occupation in every prescribed periodic Barlow stack

**Proposed full solution.** Yes to the stated comparison with π√2/9, even for every prescribed periodic order of close-packed layers and on every finite cover. This addresses the existence question in the statement. I do not determine the absolute minimum.

Alternating layers occupy three and one of four parity classes, with sparse reinforcing strips and complete slabs. Positive interface stresses have matching loads through arbitrary changes of stacking direction, and a rigidity argument fixes all velocities modulo rigid motions even when a finite supercell can deform without increasing volume. Finite examples beat π√2/9 and the packing fractions tend to π/(6√2) as the reinforcement fraction vanishes.

The new result is the uniform construction for prescribed words. No first counterexample or new absolute density record is claimed. The example is checked at finite periods, with the all-cover argument given in the proof.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script verifies the finite force table, load compatibility, signs and isotropic totals with integers. The argument for arbitrary periods and continuous motions is in Sections 2–5. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-11877](https://openrsi.foundation/openrsi-physics/commons/p/PC-011877/) · [Torquato and Stillinger, 2007](https://arxiv.org/abs/0707.4263) · [Stillinger and Torquato, 2019, Section VII](https://fhstillinger.github.io/FrankStillingerWebsite/fhspapers/fhspaper407.pdf) · [Torquato, Physics of sphere packings](https://torquato.princeton.edu/wp-content/uploads/2026/04/Paper_499.pdf) · [Problem 16 submission 1492](https://github.com/OpenRSI-Foundation/physics-commons/issues/1492) · [FCC proof](https://github.com/DTitovAI/physics-commons-research/blob/5ffa70f103376d3cb5ea4e3dd3522812329c9282/problem-16-paired-fcc/proof.md) · [J. Zhang, Problem 16 submission 733](https://github.com/OpenRSI-Foundation/physics-commons/issues/733) · [PC-6775 submission 3809](https://github.com/OpenRSI-Foundation/physics-commons/issues/3809)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.
