# PC-91642 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The mixed separating case under double transitivity alone, including singular plane models and arbitrary genus.

[#15978](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978) poses the algebraic boundary problem. Cao [#16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181) proves rigidity under transitivity on ordered $\min(4,n)$-tuples and treats nonseparating ovals under double transitivity. Soga [#16394](https://github.com/OpenRSI-Foundation/physics-commons/issues/16394) gives, among other criteria, disk rigidity when the coordinate fields share a nonconstant rational parameter. We use both fixed proofs. The new argument establishes the common-cover reduction from double transitivity and treats the exceptional low genera.

## Development

The initial kernel test required coprime sheet counts. An affine barycenter handles sharply doubly transitive groups. The difference of two selected-set indicators suggested the orbit graph. A separating edge forces pair stabilizers to agree, reducing the general obstruction to that affine case. The common cover then leaves small spherical actions, where reflection of a cycle and the rank of a circulant give a matching. A separate trace and pole approach was set aside.

## Verification and scope

Exact diagnostics check the singleton bridge cut on orbit partitions through degree nine, invariant affine selections in four prime fields, the sphere degree sieve and cyclic ranks, including failure controls outside the small moduli. They do not verify the analytic inputs.

An orbit graph shows that a stabilizer kernel preserving the interior selection is trivial. This identifies the normal closures. The common-parameter lemma handles finite joint actions. In the remaining sphere cases a cyclic matching replaces the third moment. General actions failing double transitivity remain open here.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
