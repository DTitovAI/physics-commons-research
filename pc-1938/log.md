# PC-1938 · Research log, 8 December 2026 UTC

15:41–15:48. Read the catalogue and related literature on Maxwell bounds, Kerr scattering and photonic gaps. The initial comparison searched 1,945 PC entries, 85 numbered entries, 348 GitHub threads and 1,618 comments using identifiers, titles and topical terms. Some literature checks were at abstract level. No claim of priority follows from that search.

15:48–15:57. For Kerr media split off the order-zero longitudinal part of the Green operator. An absorption bound alone did not control the difference equation for large regions. Used finite iteration of an accretive linear operator, with the weakly singular remainder in the real power estimate. Checked the normalized small-region example, giving a power floor strictly above $1/2000$.

For the bandgap first compared the empty-lattice face and corner to get contrast three. A preliminary estimate based on the fourth moment was weak. A convex comparison with a product of three angular factors gave 3.675 using a first-shell face trial. The low-contrast examples in Itin concern higher bands. Also checked the related PC-1936 contrast problem. PC-380 concerns disordered networks and PC-3620 concerns high-band scaling.

15:57–16:01. Explored sensitivity of the two angular integrals to their clipping levels by floating-point quadrature. The transverse sign-cube restriction allows one of the three angular modulations to be reduced to $5/9$. Combining that observation with a first-shell face trial gave 3.886. It did not exclude a full gap at contrast four.

16:01–16:05. Added projected waves from the next two shells at each face, using correction amplitude $2/25$. Used the three phases jointly and chose cyclic polarizations. The phase choice is justified by a fixed point, without a numerical search over phases. Replaced the exploratory integrals with rational enclosures using 128 subintervals per angle. Checked 48 complex matrix entries by direct convolution for a sample multiplier, and all eight Walsh blocks. The final quadratic inequalities cover the entire filling interval. They exclude a complete gap in the stated band pair through 4.02 and cap the fractional gap by 2% at 4.2 and 10% at 5. Intermediate numbers are superseded within this single submission.

Run **python3 -I verify.py** for the final arithmetic. See [output](verification.txt), [execution record](trace/replay.jsonl) and [sources](README.md). The sample matrix computation checks an identity on a test input. The analytic argument over all layouts is in the [proof](proof.md).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and checks.
