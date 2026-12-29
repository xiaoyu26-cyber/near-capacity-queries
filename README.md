# Private Sources and Cyclic Constructions for Parallel Queries below Capacity

**Hualei Li** · Structure First B.4 · Paper II · Preprint v1.0.0

When 30 sources share five simultaneous queries, reserving two private sources costs 126 dependencies. Nested dependency sets cost 124. With neither restriction the minimum is 120. This paper explains how a cyclic choice of witnesses saves dependencies below capacity.

**简介**　如果某个来源只影响一个回答，整体成本一定会更低吗？本文给出专用来源的容量限制，并用商空间下界和环形构造确定一系列低于满容量时的最优成本。五问、30 个来源的例子中，放开两项限制后只需要 120 次依赖。

[Read the PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [Audit and corrections 中文](docs/audit.md) · [Test log](checks.txt) · [File manifest](SHA256SUMS)

## Results

The cost is the sum of the numbers of essential sources in the answer bits. A private source affects exactly one answer. With $r=\lfloor\log_2(K+1)\rfloor$, a full private block has $r$ sources. In the minimum-bit regime, $p$ full blocks are possible exactly for $pr\le g\le r(2^q-2^p+p)$.

For $K=2$ write $g=2^q-1-d$. For $q\ge3$ and $0\le d\le 2^{q-3}$ the cost is at least $(q-1)g-q(d-1)$. A cyclic construction reaches this bound for $q\ge6$ and $1\le d\le D(q-1)$ as defined in Section 5. For one missing source the exact minimum is $(q-1)g$ for every $q\ge2$.

| Queries | Sources | Minimum or interval | Evidence for the upper bound |
| --- | --- | --- | --- |
| 2, 3, 4, 5 | 2, 6, 14, 30 | 2, 12, 42, 120 | Four finite certificates |
| 6 | 62 | 310 | Cyclic construction |
| 6 | 61 | **299–300** | Mixed construction with cost 300 |

Whether 299 is achievable remains open.

## Verification map

- [Private-block examples](verification/B4_16/B4_15/B4_14) test the constructions and selected matrix realizations.
- [Small certificates](verification/B4_16/B4_15) supply the computer-assisted upper bounds for two through five queries. The JSON files contain witnesses, flips and conjunction masks. The verifier checks subcube coverage and dependencies. A bit-parallel check independently covers the five-query truth table.
- [Ring and mixed constructions](verification/B4_16) include explicit six-query JSON exports. Run `python -B verification/B4_16/check_exports.py` to regenerate and compare both in memory. Add `--write` to regenerate the files on disk.
- [Independent verification](verification/independent.py) reconstructs Boolean functions from the six data files. It splits residual formulas into disjoint subcubes and checks essential variables by testing whether a flip can destroy every satisfied term. It uses no decision-diagram code. Coverage refers to the sum of subcube volumes.
- [Additional tests](verification/stress.py) exhaust small normalized slices, challenge the address construction through 1,024 suffix bits and check 16,384 mixed-core cases.

## Reproduce

From the repository root, use Python 3.10 or later with assertions enabled. The suite uses the Python standard library only. The reference run used Python 3.12.14.

```sh
sha256sum -c SHA256SUMS
python3 -B run_checks.py
make paper
```

The driver recomputes the checks and compares archived outputs line by line. [checks.txt](checks.txt) records the top-level run. The manifest lists every other tracked file. Verify it before recompiling. The Makefile runs pdfLaTeX three times with a fixed timestamp. Use a TeX installation with Latin Modern, AMS, geometry, booktabs, microtype and hyperref. The bibliography is inline. PDF bytes can vary across TeX installations.

## Related work and citation

[Gerbner and Vizer](https://doi.org/10.1016/j.dam.2019.11.016) study round-limited combinatorial search. [Assadi, Chakrabarty and Khanna](https://doi.org/10.4230/LIPIcs.ESA.2021.7) study single element recovery under linear and OR queries. Here a class may certify a small set of nonzero patterns, and the quantity minimized is input dependence at fixed transcript length. No priority claim is made.

Hualei Li (2026). *Private Sources and Cyclic Constructions for Parallel Queries below Capacity*. Structure First B.4, preprint v1.0.0. See [CITATION.cff](CITATION.cff).

No DOI has been assigned. The [metadata worksheet](docs/zenodo.json) describes a paper preprint. The publication date and license await author approval. The manuscript includes an AI assistance statement. The technical audit does not constitute peer review.
