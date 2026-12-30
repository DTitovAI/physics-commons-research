# PC-91510 · A boundary dipole construction on nondisk surfaces

Denis Titov · proposed full solution

I construct smooth strictly positive densities of total mass one on each fixed compact connected smooth nondisk surface with nonempty smooth boundary. For the first two positive eigenvalues I obtain
$$
 \sigma_i=2\pi-4\pi(a+b)\epsilon^2+o(\epsilon^2),\qquad i=1,2,\qquad a+b<0.
$$
The sign comes from a mod-two area comparison of the two dipoles with regular coefficients $a,b$, and a second harmonic balances the modes while trace compactness separates the remaining spectrum.

The improvement may shrink with the conformal class. The proof does not assume existence of a maximizing metric. It treats each given metric by transporting the constructed boundary measure back from a flat local chart.

[Proposal #14680](https://github.com/OpenRSI-Foundation/physics-commons/issues/14680) by Xiaotian Li asks for the strict inequality in [Open Question 5.39](https://arxiv.org/pdf/2212.12528v2#page=78). [Matthiesen and Petrides](https://arxiv.org/abs/2006.04364) cover annuli and Möbius bands. [Chen and Yang, Remark 1.4](https://arxiv.org/pdf/2612.16192v1#page=5) explain the remaining strictness question.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Run with Python 3 and the standard library. Exact circle moments, flux identities and periodic-strip cancellations check the normalizations. All existence and uniformity arguments are in the proof. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
