# A sharp three-site inequality for Euclidean ball expansion and tensor capacities

**Dev Pratap Singh** · 25 December 2026

[Read the paper](three-site-inequality.pdf) · [LaTeX source](main.tex) · [Numerical checks](compute/verify.py) · [Data](compute/trials.json)

How much must a family of pairwise intersecting balls grow before all the balls share a point? Fix a set $P$ of $n$ centers. Let $D(P)$ be the least enlargement factor that works for every admissible choice of radii. Let $D_3(P)$ be the largest value of $D$ on any triple of centers, with the radii chosen independently on each triple.

For $n \ge 4$, the main result is

$$
D(P)^2-1 \le \frac{3(n-2)}{n}\bigl(D_3(P)^2-1\bigr).
$$

When $D(P)>1$, equality holds exactly for regular simplices. Section 3 sharpens the bound using the inradii and circumradii of triangles. Section 8 shows why allowing unequal radii matters. Section 9 interprets the enlargement factor as the maximum ratio of two tensor capacities at a fixed spectral point with a Euclidean realization.

## Reproduce the calculations

Use Python 3.12 and run the following commands in this directory on macOS or Linux.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r compute/requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -I -B compute/verify.py
```

The [reference output](compute/results.txt) records the library versions and numerical results. The verifier performs two checks.

- It evaluates the trial quotients for [211 saved configurations](compute/trials.json) at 60 decimal digits of working precision. The smallest observed margin was approximately $2.77\times10^{-7}$. The archive contains the selected configurations only. Replaying them does not recover the optimizer runs or establish optimality.
- It generates 8,500 further configurations with fixed seeds and finds 65,998 feasible bases. Several bases can represent the same vertex. The search uses double precision and a feasibility tolerance of $10^{-10}$, so results close to a boundary may depend on the numerical environment.

The proofs are analytic. Appendix A explains what the numerical checks test and where rounding matters.

## Build the paper

The figures and bibliography are embedded in the source. With pdfLaTeX installed, run

```sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The resulting file is `main.pdf`. The [checksums](SHA256SUMS) cover the distributed PDF, the source and the four computational files. PDF metadata may vary across builds.

## Citation

Dev Pratap Singh. *A sharp three-site inequality for Euclidean ball expansion and tensor capacities*. 2026. [Paper and computational materials](https://github.com/DevSingh05/tensor-geometry/tree/main/papers/04-three-site-inequality).

The [paper and figures](../../LICENSE-papers) are distributed under CC BY 4.0. The [code](../../LICENSE) is distributed under the MIT license.
