# Le Gall recursion for CW_2^{⊗8} = W^{⊗16} (Theorem 5.4)

- `cw_certificates.json`: rational witnesses for every block at recursion levels m = 1, 2, 4, 8, at ρ = 2.25 and ρ = 2.371339, plus the q = 5, 6 sanity cases.
- `cw_verify.py`: standalone verifier (needs only `python-flint==0.9.0`). It rebuilds every block value and penalty in 256-bit ball arithmetic and writes `cw_results.csv`.
- `cw_search.py`: the floating-point search that produced the witnesses. It is not needed for verification.

```sh
pip install python-flint==0.9.0
cd papers/01-w-rate/compute/legall && python cw_verify.py
```

Expected lines: `2 2.25 full 8 15.375773663607393 0.427104823989094 ...` and `2 2.371339 full 8 15.718877100777704 0.414293282739670 ...`.
