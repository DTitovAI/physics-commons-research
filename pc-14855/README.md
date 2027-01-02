# PC-14855 · A signed inclusion bound for the missing wheel comparisons and explicit boxes up to fivefold spread

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Label edges $01,23,12,41,02,04,03,34$ by $a,b,A,D,p,z,q,C$ respectively. For positive integer $A,D,q,C$, nonnegative integer $p,z$, put $N=A+D+p+z+q$, $M=\min(A+D,p+z+q)$ and $\rho=Ap/(A+p)+Dz/(D+z)$. The earlier sufficient bound $a\ge M-2\rho$ for a unit spoke increase improves to $a\ge M-2\rho-(M-4)_+^2/N$ for nonnegative $a$ and every integer rim increase $b\to b^\prime>b\ge0$. A separate comparison of two finite means is sharper in some cases. For $A=D=q=2r$, $p=z=r$, $r\ge6$, every nonnegative spoke power works even for $C=1$. Separate concavity reduces the full lattice box claim to 32 corners.

Arbitrary backgrounds remain open. The negative conditional minor is an obstruction to a proposed proof criterion only. The whole box uses the previously established twenty comparisons.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. The script enumerates 288 small subset laws, 384 one-site steps and 1,920 averaged comparisons. It checks the conditional minor exactly and tests all 32 quadratic corners needed for the infinite family of boxes. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-14855 · Shifted O(3) moments on the four-rim wheel](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855) · [#9210](https://github.com/OpenRSI-Foundation/physics-commons/issues/9210) · [#10487](https://github.com/OpenRSI-Foundation/physics-commons/issues/10487) · [Fixed shuffle model](https://github.com/JD-AI-Research-Labs/physics-commons-pc14855/blob/54c57e8ea4f54f64b5cfbafe738a753fd4b237b9/shuffle.md) · [Prior large-power regime](https://github.com/JD-AI-Research-Labs/physics-commons-pc14855/blob/54c57e8ea4f54f64b5cfbafe738a753fd4b237b9/high.md)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.
