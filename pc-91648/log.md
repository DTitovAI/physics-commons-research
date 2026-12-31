# PC-91648 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Which deterministic paths can compete with a corner at arbitrary size, and does the proposed inequality hold at small sizes?

The question was proposed in [#16457](https://github.com/OpenRSI-Foundation/physics-commons/issues/16457). I found no earlier solution submission for this problem in the comparison. McKeown and Nakajima obtain the leading and square-root terms with remainder $o(\sqrt n)$. Their point-to-line lower tail is an input here.

## Development

For a candidate to win, every single detour must fit its budget. An array of unused sites lets one sum these inequalities over disjoint time intervals. Tilting by the array maximum still leaves a conditional cost at each flip. In the corner lower bound the main difficulty was the expense of requiring simultaneous bounds at different departure sites. Retaining the tilt in the bad-event estimate allows a sloping deficit to absorb rectangle curvature. Balancing the boundary cost and the cost of extending the line gives the three-eighths power. The finite recursion exploits memorylessness separately.

## Verification and scope

The standard-library program tracks one exact path histogram per enabled vertex in exponential corner growth. It checks total probability, path counts, symmetries and all maximizers for each size through eight, including all 12,870 paths at eight.

The constant in the asymptotic exclusion is unspecified. A general comparison for paths with few turns remains open. The finite calculation does not justify extrapolation.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. A separate JavaScript calculation also checked the finite enumeration. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
