# Stability and sharp rounding for the Max-Cut relaxation on triangle-free graphs

**Keren Wang and GPT-6.3 Astra (AI system)**

Research preprint · 18 December 2026

[**Read the paper**](main.pdf) · [中文导读（两页）](guide-zh.pdf) · [LaTeX](main.tex) · [Exact checks](CHECKS.md) · [Citation](CITATION.bib)

How much harder is a two-way cut than a vector assignment when the vector problem is almost as hard as possible?

For a triangle-free graph on $n$ vertices, let $D$ be the minimum number of edges that must be deleted to make it bipartite, divided by $n^2$. Write $S$ for the analogous cost in the standard Max-Cut semidefinite relaxation. A sign assignment is a special case of a vector assignment, so $S\le D$.

## Results

The maximum of $S$ is $a=7/200$. The paper determines the upper boundary of $(S,D)$ in a neighborhood of this endpoint. As $\delta$ tends to zero from above,

$$
\sup_{S\ge a-\delta}D
=a+\frac7{33}\delta+\frac{179200}{1881}\delta^2+c_*\delta^{5/2}+O(\delta^3),
\qquad c_*>0.
$$

- **Stability.** The deficit $a-S$ is comparable, up to absolute constants, to the least sum of adjacency error and squared part-mass error over partitions indexed by the 100 vertices of the Higman–Sims graph.
- **Extremizers.** With probability weights on the vertices, the boundary is attained. Up to isomorphism and splitting vertices, the optimizer has three weights, one at a distinguished vertex, one at each of its 22 neighbors and one at each of the 77 remaining vertices. Section 6 gives the equations determining those weights.
- **A finite example.** For an explicit graph on 30,000 vertices, exactly 31,502,450 edges must be deleted. Section 9 gives a rational enclosure for $S$ that shows why the linear term alone is insufficient.

The local theorem gives no numerical width for its neighborhood. The general [Erdős bipartization question](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/23.lean), which asks for $D\le1/25$ on all the graphs in question, remains open.

## Read and reproduce

[The PDF](main.pdf) states the main theorems on page 2. Section 3 contains the graph-limit argument. Sections 4–7 prove the local classification and the sharp expansion. Section 8 records two spectral consequences.

The proof uses the [trace inequality of Cai, Chen and Zhang](https://arxiv.org/abs/2610.14503v1). The paper explains how the endpoint bound follows from their result and [Pongrácz's vertex-weight maximization theorem](https://hexagonmath.org/2611.01315v1). Our independent check of the trace identity uses the original authors' pinned integer tables.

The following checks use only Python 3.10 or newer and its standard library. The first two run offline. The last one requests two public data files over HTTPS and checks both SHA-256 digests before parsing.

```sh
python check_hs.py
python check_boundary.py
python audit_trace.py --fetch
```

[Verification notes](CHECKS.md) explain the finite identities, expected outputs, offline alternative and PDF builds. The computations verify specific arithmetic and combinatorial inputs. The graph-limit and analytic arguments are given in the manuscript. This preprint has not undergone peer review or Lean formalization.

## Contributions

Keren Wang selected the problem and directed the project. GPT-6.3 Astra, an AI system, developed the arguments, wrote the manuscript and carried out the computational checks.

## 中文说明

从[两页中文导读](guide-zh.pdf)开始。第一页用五边形解释真实分组和向量分组的差别，第二页列出一个三万点例子。论文确定了向量代价接近最高值时的精确边界和达到边界的图。第 58 题要求覆盖所有无三角形图，一般情形仍未解决。
