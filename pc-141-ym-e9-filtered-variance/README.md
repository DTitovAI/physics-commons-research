# Ordered lattice representatives below the vacuum majority threshold

**Denis Titov · Independent researcher**  
[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E9/) · **conditional partial result and an abstract obstruction**

At a given physical volume, small errors after the volume limit do not give an actual mesh limit. Theorem 2 and Corollary 3 in the [proof](proof.md) give sufficient conditions to correct the prescribed centered states by a vanishing ordered norm error. The corrected states have actual inner Gram and time limits, including all approaches to zero time.

The new test uses periodic readings with two and four marked slabs, an unmarked doubled period and energy-selective filters. The input is control of bias, variance multiplied by $(1-Q)/Q$ for thermal purity $Q$, and the omitted mass. No lower bound on $Q$ uniform in mesh is assumed. This is a family of limiting tests with potentially ill-conditioned coefficients. It is not a finite precision algorithm. Sections 5 and 8 give explicit examples where the vacuum has vanishing thermal weight and the unmodified norms alternate.

Section 9 shows why extra periods alone cannot guarantee closeness. For any preassigned finite range of periods at each cutoff, two abstract models can have identical data there. For one, matching the outer target with actual inner limits costs at least $(2-\sqrt2)/4$ in ordered **squared** norm, whereas the other needs no change. The constant is attained.

The conditions have **not** been proved on a Wilson continuum trajectory. A matched reconstruction, a total set, nontriviality and phase identification still require physical input. No mass gap or full solution of YM-E9 or PC-141 is claimed.

* [Proof and assumptions](proof.md)
* [Comparisons, scope and internal checks](review.md)
* [Check program](check.py) and [expected output](checks.txt)
* [Work log](log.md), [selected technical record](trace.jsonl) and [checksums](SHA256SUMS)

Run from this directory with ordinary Python 3.9 or later and assertions enabled.

~~~sh
python3 -I -B check.py
~~~

The program uses the standard library. It tests finite identities and examples. The limit arguments are mathematical proofs, not outputs of the program.
