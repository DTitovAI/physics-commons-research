# PC-91619 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem. The same fixed-order circuit must release the data after the early budget and erase its record without any more access to those data.

[#15874](https://github.com/OpenRSI-Foundation/physics-commons/issues/15874) is the proposal by Xiaotian Li. No earlier submission addressing this joint optimum was found. Zhang, Tang and Wang determined the two separate optima and achieved a joint total coefficient of $1/4+1/\ln 4$ at optimal early delivery. The improvement concerns the number of frozen columns at that delivery time.

## Development

The size cost of the eraser depends on the widest occupied diagram, including tiny masses. I started from the reverse triangular recurrence (B23). The prefix basis (B35) led to the one-index offset in (2). In log height the required slack is an inequality between a moving integral and a squared one-sided exponential convolution. Slowly varying logarithmic slopes and a final slope of minus one half allow every fixed step below four and above three. The growing size multiplier handles the lower bound on exit probabilities. The sharper version of the physical exit estimate just before rounding matters in this argument. The last scale is held large while the dimension grows, and the slope parameter is varied only after all joins are justified.

## Verification and scope

Python standard library. Direct rotation recurrence versus the prefix formula on 92,110 cuts, 10,717 exact rational tests of compensated joins at size ratio six, and 60,006 slope tests. At size two a deliberate index omission gives zero in place of 3/4. These checks are illustrative. The analytic comparison handles every cut at all sufficiently large scales.

The proof uses the compilation, compensated short sweeps and record eraser of Zhang, Tang and Wang. Sections 2–5 give a weighted exit identity, a truncated log-height profile with strict slack, the integer joins with compensation and the two connectors. This is an asymptotic existence result with exact finite circuits. No practical dimension threshold is claimed.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
