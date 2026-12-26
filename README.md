# Tensor geometry

[Research series](https://devsingh05.github.io/math/tensor-geometry/) · [All mathematics](https://devsingh05.github.io/math/catalogue/) · [Experiments](https://devsingh05.github.io/math/experiments/) · [Source index](https://github.com/DevSingh05/math)

Papers on Euclidean geometry, tensor capacities and matrix multiplication by Dev Pratap Singh. The conversion papers identify which estimates assume ω = 9/4 or another exponent hypothesis.

Each folder under `papers/` contains a PDF, its LaTeX source and the accompanying
computations. Lean proofs share a single project under `lean/`.

| # | Paper | Folder | Lean | Version |
|---|-------|--------|------|-----|
| 1 | The rate of conversion of W-tensors into matrix multiplication | [`papers/01-w-rate`](papers/01-w-rate) | [`TensorGeometry/WRate.lean`](lean/TensorGeometry/WRate.lean) | [Revised PDF](papers/01-w-rate/w-rate.pdf) |
| 2 | The matrix-multiplication spectrum of small tensors after ω = 9/4 | [`papers/02-small-tensor-spectrum`](papers/02-small-tensor-spectrum) | — | `spectrum-v1` |
| 4 | [A sharp three-site inequality for Euclidean ball expansion and tensor capacities](papers/04-three-site-inequality/three-site-inequality.pdf) | [`papers/04-three-site-inequality`](papers/04-three-site-inequality) | — | 25 Dec 2026 |

The [first paper](https://devsingh05.github.io/math/results/w-rate/) includes a correction over the complex numbers. Under ω ≤ 2.25925, Proposition 7.1 gives r(W) ≥ 0.4426. The [original release](https://github.com/DevSingh05/tensor-geometry/tree/w-rate-v1) remains available.

## Checking

**Lean** (Lean 4 v4.33.1, Mathlib v4.33.1):

```sh
cd lean
lake exe cache get
lake build
```

CI builds the project on every push and prints the axioms of the main theorems; only
`propext`, `Classical.choice` and `Quot.sound` appear.

**Computations** (Python 3.10+):

```sh
cd papers/01-w-rate/compute
pip install -r requirements.txt
python iso_check.py   # exact check of the W⊗W ≅ CW_2 isomorphism
python certify.py     # interval-arithmetic certificate of the laser bounds
python laser.py       # optimisation, and reproduction of Coppersmith–Winograd's bounds
```

Paper 2 (needs `python-flint==0.9.0` and `sympy==1.14.0`; runs from any directory):

```sh
python -I papers/02-small-tensor-spectrum/compute/verify.py
```

Paper 4 has [instructions for building the paper and reproducing the numerical checks](papers/04-three-site-inequality/README.md). Its proofs are analytic.

## Licence

Code (Lean and Python): MIT, see [`LICENSE`](LICENSE). Paper text and figures: CC BY 4.0,
see [`LICENSE-papers`](LICENSE-papers).
