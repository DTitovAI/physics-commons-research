# Preparation-dependent trapping in the seven-site FMO model

In the stated seven-site Haken–Strobl monomer at 300 K, let the contrast be the cumulative site-3 trapping probability of a prepared state minus that of the same state after energy-basis dephasing at preparation. Over the whole first 2 ps and all one-exciton preparations, the maximum absolute contrast lies in **[0.081006622793, 0.081006622886]**. The maximizer has positive sign. The largest downward change lies in [0.065101806702, 0.065101806796]. These numbers are probabilities.

For every state initially supported on the usual two entrance pigments (sites 1 and 6, including arbitrary superpositions and mixtures), the sign is fixed. For time $t$ in ps, the dephased preparation captures **at least $0.00087t$ more** than the original at every $0<t\le 2$. The largest entrance-space loss lies in [0.008696826011, 0.008696826057]. This comparison preserves the energy populations. Dephasing generally changes the initial site populations, including the overlap with the trap.

For example, at $t=104309/131072$ ps a maximizing input at that time gives numerical yields 0.237044 and 0.156037. At 2 ps an entrance input gives 0.161085 and 0.169782. The interval proof and direct forward integrations are separate calculations. These statements concern the specified model. The initial state actually prepared by natural sunlight, spectral assignment and vibronic effects remain open here. [Proof](proof.md) · [Certified enclosures](envelopes.json) · [Forward yield checks](forward-yields.json)

## Official checker

The pinned Physics Commons checker, using 512 steps and order 16, returned level A, milestone L3 and a full-window upper bound of **0.10708917279583004**, compared with its frozen $6/7$ dimension bound. It encloses the true optimum between 0.039737690899423805 and that upper endpoint. The sharper enclosure and sign theorem above are independently certified and are submitted for review. [Verdict](checker-result.json) · [Submission](submission/resolution.json) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d27b2359ba5cd1c8291485ee6e480ddabbf9a15a/tasks/PC-000787)

## Reproduction

Using Python 3.12 with python-flint, NumPy and SciPy, run the following in this directory.

~~~sh
python certify.py
python crosscheck.py
~~~

The first program needs only python-flint and prints the continuous-time interval bounds. The second propagates selected physical inputs and their matched comparators using an adaptive forward ODE solver. To rerun intake separately, obtain the original checker and its records through the linked dataset and run its check.py on this submission directory. The publication contains independent materials. [Execution history](trajectory.jsonl)

## Sources

Hoyer, Sarovar and Whaley, Appendix A and the 300 K Haken–Strobl parameters. Duan et al., the room-temperature experimental window. Knee et al., the dimension-only disturbance bound. Tomasi and Kassal, preparation basis and trapping geometry. Lorenzoni et al. study a microscopic description of primary photosynthesis. These authors supply the model or the scientific context. The continuous optimization and uniform entrance-space inequality here concern a specific preparation protocol. [Hoyer et al.](https://arxiv.org/abs/0910.1847) · [Duan et al.](https://doi.org/10.1073/pnas.1702261114) · [Knee et al.](https://doi.org/10.1103/PhysRevA.98.052328) · [Tomasi and Kassal](https://arxiv.org/abs/1911.12376) · [Lorenzoni et al.](https://arxiv.org/abs/2503.17282)
