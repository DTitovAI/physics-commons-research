# Problem 73 · Sources, support selection and replay

This note responds to [the source and reproducibility questions in issue 288](https://github.com/OpenRSI-Foundation/physics-commons/issues/288#issuecomment-7465527709). It supplements the [original activity summary](trajectory.jsonl) and corrects the scope of the earlier independence statement. The certificate, code, bound and endpoint convention are unchanged.

## Source chronology

All times below are UTC in December 2026. The dates attached to repository revisions describe those snapshots. I do not know when the text first appeared online. The task's scientific source cutoff was 24 November 2026.

* **1 December, 21:42:46.** The [release card at af68daf](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg3-exposure/blob/af68dafc0aff17172cb3fe61f6bf23e7bdb47dd5/README.md) has README Git blob `fb6820a19c59f4e8b3258654c551bf440a73c49a`. This matches the copy available in the earlier project work on **4 December at 09:20:27**. That public description already made the third finite difference visible. The later [card at e96913f](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg3-exposure/blob/e96913f12cfb4ab43d8d80cad803d205ac5bdeef/README.md) is dated **4 December, 18:01:01**, README Git blob `e573e0824008297a6088beb7f055ccee937d150a`. This is the release used for the task and checker in the dedicated 6 December run.
* **2 December, 18:41:20.** Ricardo Pinho opened [issue 61](https://github.com/OpenRSI-Foundation/physics-commons/issues/61). The recorded issue update time is 19:36:03 that day, which need not be a body edit. Its title was already visible in earlier project work. The body consulted at **19:38:52–19:38:58 on 6 December** agrees with the body retrieved on 7 December, SHA-256 `7a3c8c866d93eb598a46dd27a76d9f1ce7a4a0e41e92e8d59928c39a1307f666` of the UTF-8 GitHub API body. It clarified the weight-two sign, the ratio $g_2/g_1^2=-1$ and the 2.948465801415 comparison. The companion overlap inequality in that discussion is not used in the proof.
* **5 December, 07:52:47.** The [project index at e86eae7](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/e86eae7d27e1c264e34d789f774e82e3d0bc0aba/data/commons.json) matches the copy used at about **19:37 on 6 December**, SHA-256 `8b5876f657f7b3808e94e22e74572ad799b461150c2de74f8c09cd1b3bd3859c`. It identifies [D21](https://openrsi.foundation/openrsi-physics/#D21) with the 7/2 result. The public summary consulted at **19:39:22** also indicated a stationary construction, 4,823 blocks and approximately 3.503. The phase description was reviewed again at **19:53:48**.

Thus the run had post-cutoff information. D21 set the comparison target and made the stationary approach and a useful phase combination salient. Issue 61 informed the endpoint convention. I cannot rule out influence on the early choice of phases. The later rereading does not establish an unexposed search. Neither public description supplied the degree-seven/eight support rules below. No previous solution code, witness coefficients or solver trajectory was imported. The pre-cutoff methodological reference is [Zhao et al., v2, 12 November](https://arxiv.org/abs/2611.07388v2) for two-atom moment and sum-of-squares bounds. [Locher et al., Table II](https://arxiv.org/pdf/2512.00843v2#page=23) gives a numerical comparison only. I leave the eligibility of that prior exposure to the maintainers. The reconstruction below shows what can be verified from the task and the submitted construction.

## Derivation from the boundary conditions

Use the [spinor equations](proof.md) with $X_j=i r_j$. A ground-amplitude monomial with signed powers $(u,v,w)$, counting conjugates negatively, changes from 1 to $(-1)^v z^{u+2v+3w}$. For a real jump independent of the unknown unit phase, a term contributing to the constant difference must have $u+2v+3w=0$ and odd $v$. This follows also by averaging over $z$. Thus $(2,-1,0)$, $(1,1,-1)$ and the third difference $(3,-3,1)$ are among many candidates. No single such vector is prescribed. The [repeated run](search/repeat-2026-12-07.txt) lists all 18 surviving ground-phase representatives.

The block key in [rebuild.py](search/rebuild.py) consists of sector charge $r=u+2v+3w$, optical charge $s$ (net excited amplitudes and drive), and parity $k$ of the total count of sector-two and drive factors. A conjugate product of words of the same key is neutral and even. Differentiation introduces one drive or conjugate drive while preserving sector and optical charge. Accordingly `allF` takes storage words of key $(0,0,1)$ whose derivatives fit the product span after sphere reduction, with the linear-in-excitation terms constrained to cancel. It also enumerates the odd-$v$ boundary words explicitly, up to conjugation, subject to its support and degree limits. These are restrictions of a search, not a completeness theorem for all storage functions.

## Empirical support selection

The following dated implementation and numeric checkpoints summarize the search on **6 December**. Command names refer to the exploratory run. The consolidated script used for replay is linked above.

* **19:44:25** · Sector, optical and parity keys implemented. The degree-six objective was about 3.469666.
* **19:48:38–19:51:03** · Added signed sector powers and tested alternating signs. A sparse degree-seven run reached 3.496360. A high-phase supplement to degree five reached only 3.382030.
* **19:51:14** · The diagonal scan exposed degree-seven multiplicity patterns including $(5,2,0)$, $(3,2,2)$ and $(4,2,1)$. This suggested retaining mixed first/second-sector words with few sector-three factors.
* **19:51:41–19:51:47** · The combined support search (`combo.py 2 run`, now `makeB(2)`) produced a span of 8,630 and 2,840 real storage candidates. See the [original numerical transcript](search/numerical_run.txt) and [conversion output](search/recovery.txt).

For reproduction, `makeB(2)` starts with a reduced degree-six core. Write $(a,f,c)$ for the sector multiplicities before adding an optional drive, $t=a+f+c$, and $P=|u|+|v|+|w|$. The core uses words containing an excited amplitude, $s\ge1$, and the filters in `makeB` for degrees five and six. For the two additional degrees it tries both the word and the word times one drive. Require at least one excited factor, $a\le6$, $f\le5$, $c\le2$, $-2\le r\le4$, $1\le s\le3$, $uv\le0$, $vw\le0$, $uw\ge0$.

* At $t=7$ require $P=7$ or $(a\ge2,f\ge2)$ or $(a\ge4,f\ge1)$. Also require $|r-1|\le2$ or $P=7$.
* At $t=8$ require $|r|\le2$ and either $P=8$ or all of $s\le2$, $a\ge3$, $f\ge2$, $P\ge4$.

These truncations were empirical choices to limit block dimensions. The sector signs favor cancellation of weighted charge, while the ground-state jump alone does not dictate the degree or counts. They produce 143 blocks of maximum order 276 and 632,236 lower-triangular variables. The proof checks the resulting exact identity and positivity independently of these heuristics.

## Fresh search on 7 December

Run the [documented build and search commands](README.md#optional-numerical-search) on a copy of `search/` without an existing kernel or reconstructed witness. The search uses the task dynamics, the support above and a diagonal reserve of $10^{-7}$. It converts iterate 27. No D21 data or earlier witness is a runtime input. This replay uses the already selected support and cannot erase earlier exposure.

The [fresh transcript](search/repeat-2026-12-07.txt) starts at 10:03:57 Dubai time (06:03:57 UTC). [The unmodified local benchmark checker](search/repeat-verdict.json) gave L4, score 100 for $496969767689273/140737488355328=3.531182583239975\ldots$, file SHA-256 `32360e7c292ed3fd26fe68512681bdefd162a4516b3a1a7d9e430497cb17b352`. The repeated numerical search gave a slightly weaker witness. The [original file](submission/certificate.json) again passed the same checker for $31060611855295/8796093022208=3.531182739527\ldots$. The latter remains the submitted bound. The checker evaluates the exact certificate and makes no source-eligibility or external-review decision.
