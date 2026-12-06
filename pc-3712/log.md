# Research record for PC-3712

6 December 2026 · Denis Titov · OpenAI Codex (GPT-6)

1. Read the public statement and the four listed sources. Checked related papers on the torus, the finite interval, uniqueness, and density approximation. The real-line issue appears explicitly in Section 2.2.3 of Corso and Garrigue. The search included real-line inverse Kohn–Sham, spinless v-representability, binding, tails and the logarithmic derivative. No earlier matching result was located in this search or in the initial 274 GitHub threads.
2. Considered a direct minimization over a unit vector of orbitals. Stationarity alone leaves spectral ordering unresolved. Used Corso's finite-interval theorem instead, keeping the variational inequality on the complement throughout exhaustion.
3. Derived a uniform kinetic bound at fixed density. A divergent gap between occupied energies would separate the limiting orbitals into two groups with disjoint supports. Strict positivity and connectedness exclude this. Wronskians recover the angular derivatives locally and the tail bound controls them globally.
4. Checked the possible threshold-eigenvalue loophole. The nonnegative complementary form and simplicity first bound the number of zeros without using strict binding. Logarithmic derivative estimates then separate the top orbital on each tail. This reduces strict binding to a weighted integration by parts. Reviewed the left tail by reflection and the treatment of endpoint distributions.
5. Ran `python3 check_examples.py`. For N from 1 to 10 all 55 one-body equations and 165 distinct orbital pairs passed the exact polynomial checks, along with ten potential reconstruction and endpoint tests. See [output](examples.txt). Gaussian and algebraic tails in the proof distinguish the two uniform requirements.
6. The official classification is expert review. No checker verdict is claimed. The public activity file is a concise reconstruction from the retained record and tests. A raw model transcript is not included.

The proposed solution is limited to the potential class and binding convention of the stated real-line problem.
