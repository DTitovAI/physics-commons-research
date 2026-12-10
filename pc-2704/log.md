# Verification log for PC-2704

10 December 2026. The public problem card asks for two endpoint estimates on periodic spin lattices with a finite-range starting Hamiltonian and exact local indistinguishability. Its listed source for the question is Gong et al. (2017). The public comparison at 11:12 UTC covered 460 GitHub threads and 2,115 comments. No related submission or accepted solution was found in that search.

The written derivation gives finite-volume estimates uniform along the interpolation. Equation (1) bounds the cost of omitting long physical bonds. Equations (2)–(4) combine the published physical-time bound with a finite-range bound for the truncated Hamiltonian. Equations (5)–(9) control the transport of growing support. The last section gives a second derivation on the subrange $p>3D$.

Four Lean lemmas passed locally, with their axiom dependencies printed. Exact Python checks covered 225 rational parameter choices, 1,772,206 periodic site pairs, 917 contractible patches and 39 winding controls on six toric codes, 303 isolated-band examples and 74 parameter pairs in a perturbed toric code. The files include the complete code and outputs. [Python](verify.py) · [Lean](submission/Solution.lean) · [Verification events](trace/verification.jsonl)

The official participant endpoint on Hugging Face returned HTTP 401 (GatedRepo). The official program did not run. A mathematical review is requested for the finite-volume proof, particularly the scale induction in section 3. OpenAI Codex assisted with literature review, the mathematical derivation, code and writing.
