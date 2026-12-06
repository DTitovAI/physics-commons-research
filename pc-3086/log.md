# Research log, 6 December 2026

Denis Titov, independent researcher. Research assistance by autonomous OpenAI Codex (GPT-6). This activity summary and the linked commands omit private paths, account details and any restricted source files.

## Scope and literature

Consulted the PC-3086 page, registry, previous submissions and references on locality, regularized commutators and impenetrable particles linked in README. A related charge representation appeared in my PC-1067 work, issue 269. The thermal commutator problem and estimates here are distinct.

## Analysis

Derived the Gibbs charge reduction, the complex pole scale and an upper length bound for arbitrary fixed local fields. A one-body estimate alone would leave the role of the internal colour unresolved. Used S squared equal to n and a uniform imaginary-time estimate to transfer the bound to the traceless spin. Kept temperature fixed before taking the long-distance limit.

## Reproduction

Ran python3 -I check.py using NumPy and SciPy. In 27 tests on chains of four, five and six sites the charge and projector identities agreed within 5e-16 in absolute value. The scaled Bessel value at order 10,000 was 0.4473072911. See results.json. No speed is inferred by fitting these finite data. Expert review is needed for the analytic proof and the model scope.
