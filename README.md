# Bipartite distance energy in three dimensions

[Manuscript, version 13 (PDF)](Bipartite-energy-v13.pdf) · [LaTeX](Bipartite-energy-v13.tex) · [Optional supplement (PDF)](One-view.pdf) · [Supplement source](One-view.tex)

**Proposed result for review.** This concerns the spatial part of Problem 4 in Paul Erdős, *Eureka* 51 (1992), p. 46. The [current #661 entry](https://erdosproblemaday.com/problem/661) asks about the plane. The planar question remains outside the claim.

## What is being compared?

Take two disjoint sets of $n$ points in three-dimensional Euclidean space. Count the distinct distances across all $n^2$ pairs with one endpoint in each set. Write $g_3(n)$ for the minimum of this count and $f_3(n)$ for the minimum number of distinct positive distances among $2n$ points **in the same dimension**. The question is whether $g_3(n)/f_3(n)$ tends to zero. A cubic grid alone explains why the planar benchmark would be too large in space. The proposed lower bound gives the other direction for the spatial benchmark.

For finite $X,Y$ in three dimensions with $1\le m=|X|\le n=|Y|$, let $r(t)$ count ordered pairs in $X\times Y$ at distance $t$. The manuscript proposes an absolute constant $C$ such that

$$
\sum_{t\ge 0}r(t)^2 \le C\big((mn)^{5/3}+mn^2\big).
$$

The sets may intersect. For $m=n$, Cauchy–Schwarz gives at least a constant times $n^{2/3}$ distances. Splitting a minimising set gives $g_3(n)\le f_3(n)$ and a grid gives $f_3(n)=O(n^{2/3})$. Together these would keep the ratio bounded away from zero. Setting $X=Y$ would give the dimension-three instance of [Lu and Meng, Conjecture 4.4](https://arxiv.org/abs/2211.12682).

## How to read the proof

The method builds on the ordinary distinct-distance work of [OpenAI](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-higher-dimensional-Erdos-distinct-distances-conjecture-September-23-2026/paper.pdf) following [Tidor, Yu and Zakharov](https://arxiv.org/abs/2608.14454). The introduction describes the adaptations, earlier formulations and related work.

| Sections | What to check |
| --- | --- |
| 1 | Reduction to disjoint sets with $m\le n\le m^2$, including the treatment of zero length. |
| 2–6 | A single choice of segments across multiplicity scales, with direction constraints towards the smaller set. |
| 7–9 | The estimates required for the comparison graph and the use of vanishing orders when many neighbours yield one line. |
| 10 | The separate noncollinear case for very unequal sizes. |
| 11–12 | Component ranks and concentration of families of flats. |
| 13–17 | Bounds for motions with many incidences and summation over their multiplicities. |

The six-page supplement gives an alternative argument for the global restriction rank estimate. The main manuscript can be read independently. For the historical question, see *Eureka* 51, printed p. 46 (scan p. 49), available through the [Archimedeans’ archive](https://archim.org.uk/publications/).

## Reproducing the finite checks

From the repository directory, run Python 3.10 or later with the standard library only.

```sh
python -I -S -B check.py
```

[check.py](check.py) verifies the four manuscript files, checks affine inequalities using exact fractions, and enumerates all red/blue colourings for pairs of nonempty subsets of three six-point examples. It then runs [one_view.py](one_view.py), which compares ranks computed by coefficient extraction and by evaluation on translated grids for 24 examples. The script compares the output with [checks.txt](checks.txt). [SHA256SUMS](SHA256SUMS) lists the hashes of all other files.

To build separate reading copies, run pdfLaTeX twice on each source in a fresh directory. The supplied PDFs preserve the exact versions reviewed internally. PDF metadata and rendering can vary with the TeX distribution.

## Contributions and status

Lidia López Sanz initiated the project, specified the research and verification goals and authorised this submission. OpenAI Codex (GPT-6) developed and wrote the mathematics, the text and the code, building on earlier project drafts. Separate Codex sessions attempted to refute the arguments. These finite checks illustrate specific steps. Partial Lean work remains conditional and is outside this package. Independent human review and a complete formal proof remain outstanding. No claim of priority, human verification or journal acceptance is made.
