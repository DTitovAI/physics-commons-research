# PC-4462 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Which step connects the weakest force to the global minimum gap, and what must replace it if the field along that opening is correlated with nearby gaps?

No earlier submission for PC-4462 was found in the comparison. Related results include [#12743](https://github.com/OpenRSI-Foundation/physics-commons/issues/12743) on contact-opening coefficients and localization, and [#14954](https://github.com/OpenRSI-Foundation/physics-commons/issues/14954) on the splitting of buckler-adjacent and bulk gap statistics. The present criterion tests the first collision along a particular nonlinear opening.

## Development

The contact plane first gave an exact endpoint and a simpler chord test. Allowing all other contacts to open on the chord left a larger barrier. Prescribing the weak squared slack instead gives a fixed-point problem with the chord defect as a common factor. A signed change in one unused shift supplies an exact opposing pair. Direct LP runs initially included rattlers. Restriction to the loaded core and box bounds on the full contact response gave a stricter return diagnostic. The global small-gap count then excludes bulk hits over an entire force window at once.

## Verification and scope

The exact check uses standard-library rational arithmetic to verify the contact matrix, positive equilibrium, contraction and opposite outcomes. For the separate [preparation diagnostic](probe.py), run `python3 probe.py` with NumPy 2.3.5 and SciPy 1.16.3 on Python 3.12. See the [recorded run](probe.txt). The LP path can vary by solver version and machine. Numerical counts are illustrative.

The product formula for unused shifts is for a specified reference law. Compression can reweight this law. A floating-point diagnostic on 144 sequential LP trials found 16 returns and 52 hits, including 27 local hits. The test left 76 trials undecided. The actual asymptotic selection mechanism for the reported MK preparation remains unresolved. The comparison with near-FCC is qualitative.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, pypdf, NumPy and SciPy were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
