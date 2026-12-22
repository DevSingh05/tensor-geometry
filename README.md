# tensor-geometry

Results on the asymptotic spectrum of tensors and matrix multiplication, building on the
recent determination of the matrix multiplication exponent ω = 9/4
([openai/math](https://github.com/openai/math)).

Each paper has its own folder under `papers/`, with the LaTeX source, the PDF and the
scripts behind every number in it. Lean proofs live in one Lean project under `lean/`, so
later papers can reuse earlier ones. Each posted version of a paper is tagged; the paper
cites its tag.

| # | Paper | Folder | Lean | Tag |
|---|-------|--------|------|-----|
| 1 | The rate of conversion of W-tensors into matrix multiplication | [`papers/01-w-rate`](papers/01-w-rate) | [`TensorGeometry/WRate.lean`](lean/TensorGeometry/WRate.lean) | `w-rate-v1` |
| 2 | The matrix-multiplication spectrum of small tensors after ω = 9/4 | [`papers/02-small-tensor-spectrum`](papers/02-small-tensor-spectrum) | — | `spectrum-v1` |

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

## Licence

Code (Lean and Python): MIT, see [`LICENSE`](LICENSE). Paper text and figures: CC BY 4.0,
see [`LICENSE-papers`](LICENSE-papers).
