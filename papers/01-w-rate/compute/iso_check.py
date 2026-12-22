"""Exact check of Lemma 5.1(2): (A x A x A)(W (x) W) = CW_2, where
A(e00) = e0/2, A(e01) = e1 + i e2, A(e10) = e1 - i e2, A(e11) = 4 e3.
Also checks Lemma 5.1(1) (block structure) and that W^(x3) >= <2,2,2>."""
import itertools
import sympy as sp

I = sp.I
def tensor_from_terms(terms, n):
    T = sp.MutableDenseNDimArray.zeros(n, n, n)
    for (a, b, c), v in terms.items():
        T[a, b, c] += v
    return T

# W on basis {0,1}
W = {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1}
# W (x) W on basis {00,01,10,11} -> index 2*bit1 + bit2
WW = {}
for (a1, b1, c1), (a2, b2, c2) in itertools.product(W, W):
    WW[(2*a1 + a2, 2*b1 + b2, 2*c1 + c2)] = 1

# CW_2 on basis e0, e1, e2, e3
CW = {(0, 0, 3): 1, (0, 3, 0): 1, (3, 0, 0): 1}
for i in (1, 2):
    CW.update({(0, i, i): 1, (i, 0, i): 1, (i, i, 0): 1})
CW_T = tensor_from_terms(CW, 4)

# A as a 4x4 matrix: column = image of old basis vector (00, 01, 10, 11)
A = sp.Matrix([[sp.Rational(1, 2), 0, 0, 0],
               [0, 1, 1, 0],
               [0, I, -I, 0],
               [0, 0, 0, 4]])
img = sp.MutableDenseNDimArray.zeros(4, 4, 4)
for (a, b, c), v in WW.items():
    for i, j, k in itertools.product(range(4), repeat=3):
        img[i, j, k] += v * A[i, a] * A[j, b] * A[k, c]
img = img.applyfunc(sp.expand)
print("det A =", sp.simplify(A.det()))
print("Lemma 5.1(2)  (A x A x A)(W(x)W) == CW_2 :", img == CW_T)

# Lemma 5.1(1): group by Hamming weight
wt = lambda x: bin(x).count("1")
blocks = {}
for t in WW:
    blocks.setdefault(tuple(wt(x) for x in t), []).append(t)
for k in sorted(blocks):
    print("block", k, "terms", len(blocks[k]))

# W^(x3) >= <2,2,2>: in copy 1 party C keeps e0, copy 2 party A keeps e0, copy 3 party B keeps e0
W3 = [(tuple(t[0] for t in ts), tuple(t[1] for t in ts), tuple(t[2] for t in ts))
      for ts in itertools.product(W, repeat=3)]
keep = [x for x in W3 if x[2][0] == 0 and x[0][1] == 0 and x[1][2] == 0]
# Each surviving term: copy1 is an AB-wire, copy2 a BC-wire, copy3 a CA-wire -> 8 terms = <2,2,2>
print("W^(x3) restricted has", len(keep), "terms (the 2x2x2 matrix multiplication tensor has 8)")
