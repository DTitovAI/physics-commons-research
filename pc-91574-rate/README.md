# PC-91574 · Josephson current ambiguity from transmission moments

[Proof](proof.md) · [Exact certificate](check.py) · [Expected output](check.txt) · [Work log](log.md) · [Technical selection](trace.jsonl) · [Checksums](SHA256SUMS).

Section 2 proves the improved upper bound. Sections 3–5 give the two-sided remainder for finite channel lists. Section 6 gives an alternative algorithm for the common limit with certified error. The existence of the limit and its computability were previously shown in #15834. The lower endpoint quoted from #16209 is not part of the new certificate.

Run `python3 check.py` with assertions enabled in this directory. Tested with Python 3.12.14 and python-flint 0.9.0. To install the dependency in a suitable Python environment use `python3 -m pip install python-flint==0.9.0`. The certificate uses integer and rational polynomials. The output pairs are leaf counts and maximum depths. Initial counts of negative coefficients precede subdivision. The last 900 comparisons are a diagnostic. The script does not run the asymptotic linear programs, whose size bounds are theoretical. No external verdict is claimed.
