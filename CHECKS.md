# Verification notes

The paper is a mathematical argument with a computer-assisted input. These programs isolate the finite checks so that readers can examine them independently. None is a proof assistant or an optimization solver. Python 3.10 or newer suffices. They use the standard library and raise an exception if a check fails.

## 1. The graph and the bisections

```sh
python check_hs.py
```

The program constructs a 22-point design from the weight-seven words of a binary cyclic code. It checks all 1,540 triples, builds a graph from the 22 points, 77 blocks and a distinguished vertex, and verifies degree, symmetry and every codegree. The uniqueness theorem cited in the paper identifies this graph.

Two explicit permutations are tested against every adjacency row. Breadth of the action is checked by generating the three ordered-pair orbits, of sizes 100, 2,200 and 7,700. This verifies vertex transitivity and the two transitive classes of ordered pairs of distinct vertices used in Sections 4 and 6.

To obtain cuts, choose seven of the 22 points to receive the sign of the distinguished vertex. For a block meeting this set in one or three points, assign the same or opposite sign, respectively. Keep the choices where this works for all blocks. The program verifies each of the resulting 352 bisections directly, including the internal degree seven, the three uncut edge counts and all pair correlations. It also checks the scalar inequalities used in the independent-set and fourth-degree arguments.

Expected output

```text
srg(100,22,0,6), ordered-pair orbits: 100 2200 7700
352 bisections, 7/147/196 uncut edges by layer, all 4,950 correlations
independent-set and fourth-degree scalar inequalities passed
```

## 2. Boundary coefficients and the worked example

```sh
python check_boundary.py
```

For the two signs in Section 6 the script evaluates the original three-class weights in rational formal series modulo $t^6$. It solves the scalar stationarity equation by Newton iteration in this ring and substitutes into the vector cost. This is a different calculation from expanding the minimum using its first two derivatives at 8. The fourth-order result is also compared to the calculation with the two spectral projections.

The 30,000-vertex example is checked separately. Bisection brackets the stationary point with rational endpoints. The value at the left endpoint of the bracket and its tangent line enclose the minimum. The comparison of deletion costs uses the signless quadratic form as detailed in Section 9.

Expected output

```text
y(0) = 924/95, fourth coefficient = 1138368/475, winning fifth coefficient = 4032099456/45125
envelope coefficients = 7/33, 179200/1881, positive term in delta^(5/2)
example: 30000 vertices, 31502450 uncut edges, 0.03498722863383780 < S < 0.03498722863383781
```

## 3. The external trace inequality

The certificate and its original proof are due to Dongxiu Cai, Zhengbo Chen and Xiao-Dong Zhang, [arXiv:2610.14503v1](https://arxiv.org/abs/2610.14503v1), equations (25)–(30) and (40). The data come from their [pinned revision](https://github.com/Diudiutse/triangle-free-signless-laplacian/tree/a686eab8f50ace7149192f0e349a20d4af6287d3/programs). The script follows the row conventions required by these tables. It does not run the authors' programs or read serialized graph catalogs.

Run either of the following commands. The first reads the files over HTTPS into memory. The second reads local copies of both files from one directory.

```sh
python audit_trace.py --fetch
python audit_trace.py --tables path/to/programs
```

The SHA-256 digests below apply after normalizing Windows line endings to LF. The reader checks the digests, then decodes inert data expressions from the two source files using Python's abstract syntax tree.

| Input | SHA-256 |
| --- | --- |
| [spectral_data.py](https://raw.githubusercontent.com/Diudiutse/triangle-free-signless-laplacian/a686eab8f50ace7149192f0e349a20d4af6287d3/programs/spectral_data.py) | `ac2842bca683130def754db8a978889ccad0d70e3a4a9964aa41113eed24c16a` |
| [sigma_data.py](https://raw.githubusercontent.com/Diudiutse/triangle-free-signless-laplacian/a686eab8f50ace7149192f0e349a20d4af6287d3/programs/sigma_data.py) | `f30fefe3da4bbeefb9c02a8a7af107a1280caf113693e63443404717ef61dfb1` |

### What is checked

For each triangle-free graph $H$ of order eight, let $F_H$ be the matrix of the five test columns after expanding the products as simple graph patterns and replacing each density by its injective density in $H$. Let $C_H^\sigma$ count ordered permutations of the eight vertices inducing the labeled type $\sigma$ on the initial positions and the specified pair of flags on the two extensions. The identity is

$$
\operatorname{tr}(R F_H)
+\frac{2^{80}}{8!}\sum_\sigma a_\sigma^{-2}
\operatorname{tr}\big(V_\sigma(qI+X_\sigma)V_\sigma^{\mathsf T} C_H^\sigma\big)=0,
\qquad R=L(qI+X_*)L^{\mathsf T}.
$$

1. The checker verifies that $L$ is invertible lower triangular and that the central symmetric matrices have positive, strictly dominant diagonal entries. This proves the needed definiteness by congruence.
2. It adds one vertex at a time, trying every independent subset for the new neighborhood. Partition refinement and individualization identify isomorphic copies. The numbers of classes in orders one to eight are 1, 2, 3, 7, 14, 38, 107 and 410.
3. It expands the test columns using fresh formal positions for each expectation, merges repeated edge factors and discards triangles. After collecting isomorphic terms, the trace uses 75 patterns. Injections of an $s$-vertex pattern into $H$ receive the multiplicity $(8-s)!$.
4. For each of 66 types it constructs the flag index in the order of the integer tables. The ordered roots remain fixed. For $k$ roots each private set has size $m=\lfloor(8-k)/2\rfloor$. An unordered pair of disjoint private sets contributes $2(m!)^2$ permutations, since at most one position remains unused.
5. It clears denominators and evaluates every identity with integers. The last line must read `410/410 exact identities passed`, after `1650 strict diagonal dominance checks passed`.

For the connection to the trace inequality, sample eight vertices independently and keep all eight positions even if some sampled vertices coincide. Conditional on the roots, the two private groups are independent. Averaging their flag products therefore gives positive semidefinite matrices. The original paper proves this passage from the finite identities to the sign of the trace. The equality argument in Section 3 of our paper uses only the trace inequality and does not import the additional equality certificates in the later revision.

## 4. Rebuild the documents

The two documents are standalone TeX sources, each with its own embedded drawing. The English bibliography is included in `main.tex`. A full TeX Live distribution with pdfLaTeX, XeLaTeX and Fandol fonts is sufficient. The release was built with TeX Live 2026.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error guide-zh.tex
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error guide-zh.tex
```

The resulting files are `main.pdf` (21 pages) and `guide-zh.pdf` (2 pages). PDF metadata or font-subsetting details may vary across TeX distributions. The release builds used `SOURCE_DATE_EPOCH=1797552000` and `FORCE_SOURCE_DATE=1`.
