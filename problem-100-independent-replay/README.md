# Single-output Strange-state fidelity at up to nine inputs

[proof.md](proof.md) gives the result, equality cases and operational
assumptions. [certificate.md](certificate.md) proves the coverage and
arithmetic claims and explains the exact finite checks.

Run `./reproduce.sh` from this directory to generate all graphs again
and verify the inequalities. The script requires a C++17 compiler with
128-bit integer support. The complete reproducible computation uses no
network or external graph data.

The graph lists and automorphism counts are included for inspection.
The script starts from the one-vertex graph. Files mass.txt, direct.txt,
validation.txt and reproduction.txt document the checks.
Use `shasum -a 256 -c scientific.sha256` to verify the included files.
