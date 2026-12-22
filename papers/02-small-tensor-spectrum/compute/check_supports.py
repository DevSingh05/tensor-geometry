"""Independent enumeration and exact checks. Run python check_supports.py (works under -I)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
from itertools import combinations, permutations, product
from functools import lru_cache
from math import lcm
import sympy as sp

P = tuple(permutations(range(3)))
GRID = tuple(product(range(3), repeat=3))


def antichains(candidates=GRID, chosen=()):
    yield chosen
    for i, x in enumerate(candidates):
        rem = tuple(y for y in candidates[i+1:] if any(a > b for a,b in zip(x,y)))
        yield from antichains(rem, chosen + (x,))


def full(S):
    return all(len(set(axis)) == 3 for axis in zip(*S)) and bool(S)


def canonical(S):
    # Once the first two coordinates are fixed, assign third labels in
    # order of first appearance. This shortcut is valid on free supports.
    assert len(S) == len(set(S))
    for i,j in combinations(range(3),2):
        assert len(S) == len({(x[i],x[j]) for x in S})
    def images():
        for i,j,k in P:
            for a,b in product(P, repeat=2):
                labels = {}
                yield tuple((u,v,labels.setdefault(w,len(labels))) for u,v,w in
                            sorted((a[x[i]],b[x[j]],x[k]) for x in S))
    return min(images())


def incidence(S):
    return sp.Matrix([[int(x[i] == j) for i in range(3) for j in range(3)] for x in S])


def weights(S):
    basis = incidence(S).nullspace()
    if not basis:
        return None
    # Each of 9 differences is a polynomial in t of degree < d, with
    # at most d-1 roots unless identically zero.
    for t in range(1, 9*(len(basis)-1)+2):
        w = sum((t**j*v for j,v in enumerate(basis)),sp.zeros(9,1))
        if all(len(set(w[i:i+3]))==3 for i in (0,3,6)):
            denom = lcm(*(int(x.q) for x in w))
            assert incidence(S)*w == sp.zeros(len(S),1)
            return tuple(int(x*denom) for x in w)
    return None


@lru_cache(None)
def tight_classes():
    full_antichains = [S for S in antichains() if full(S)]
    classes = sorted({canonical(S) for S in full_antichains}, key=lambda S:(len(S), S))
    tight = [S for S in classes if weights(S)]
    print('Full antichains, symmetry classes, tight classes:',len(full_antichains),len(classes),len(tight))
    return tight


def code(S):
    return ' '.join(''.join(map(str,x)) for x in S)


def strassen(coeff):
    X,Y,Z = [sp.Matrix(3,3,lambda j,k: coeff.get((i,j,k),0)) for i in range(3)]
    O = sp.zeros(3)
    return sp.Matrix.vstack(sp.Matrix.hstack(O,Z,-Y), sp.Matrix.hstack(-Z,O,X), sp.Matrix.hstack(Y,-X,O))


def check():
    from orbits import families, coefficients, TIGHT, MINIMAL, M, N
    classes = tight_classes()
    assert len(classes) == 15 and set(TIGHT.values()) == set(range(1,16))
    for i,S in enumerate(classes,1):
        rank = incidence(S).rank()
        assert rank == len(S) - int(i >= 14)
        print('T%02d'%i,code(S),'rank',rank,'weights', weights(S))
    a,b,c = sp.symbols('a b c')
    rows = list(families())
    assert len({r['id'] for r in rows}) == len(rows) == 31
    assert {r['id'].rstrip('ef') for r in rows} == set(M)|set(N)|{'S1','S2','S3','S4'}
    for r in rows:
        name = r['id']; base = name.rstrip('ef')
        coeff = coefficients(name,a,b,c)
        S = r['support']
        assert S == sorted(coeff) and r['nonzero'] and full(S)
        assert r['tight'] == bool(weights(S))
        if r['tight']:
            assert canonical(S) == classes[TIGHT[base]-1]
        for i,j,k in P[::2]:
            mat = sp.zeros(3,9)
            for x,v in coeff.items():
                mat[x[i], 3*x[j]+x[k]] = v
            assert any(len(sp.Poly(d,a,b,c).terms())==1 for cols in combinations(range(9),3)
                       if (d:=mat[:,cols].det()) != 0)
        K = strassen(coeff)
        det = sp.expand(K.det(method='domain-ge'))
        if base=='S1':
            formula = (a**3-b**3)*(a**3-c**3)*(b**3-c**3)
            assert sp.expand(minor(K,'0123456','0123457') - a*b**2*c*(c**3-a**3)) == 0
        elif base in ('S2','M21','M22'):
            formula = a**3*b**3*(a**3-b**3)
            assert minor(K,'0123456','1234578') == a**4*b**3
        elif base.startswith(('S4','M4')):
            formula = -2*a**9
        else:
            formula = 0
            if base.startswith('M3'):
                row_indices = '0123567' if base in ('M31','M32') else '1234567'
                assert minor(K,row_indices,'1235678') == -a**6
            elif base not in MINIMAL:
                assert max(strassen({(x[i],x[j],x[k]):v for x,v in coeff.items()}).rank()
                           for i,j,k in P[::2]) >= 7
        assert det == sp.expand(formula)
        assert r['br'] == (3 if base in MINIMAL else 4 if det==0 or name.endswith('e') else 5)
    print('Verified flattenings, support labels and border-rank formulas:',len(rows),'strata')
    return len(classes),len(rows)


def minor(K,rows,cols):
    return sp.factor(K.extract(list(map(int,rows)),list(map(int,cols))).det(method='domain-ge'))


if __name__=='__main__':
    check()
