"""Numerical companion to A sharp three-site inequality for Euclidean ball expansion and tensor capacities.

Run with OPENBLAS_NUM_THREADS=1 python verify.py. These are diagnostics,
not interval bounds. All coordinates in trials.json are decimal input.
"""
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
import mpmath as mp
import numpy as np
import scipy
from scipy.spatial.distance import pdist, squareform


def replay():
    """Evaluate feasible trial quotients from two optimizer batches."""
    mp.mp.dps = 60
    data = json.loads(Path(__file__).with_name('trials.json').read_text(),
                      parse_float=mp.mpf)
    margins = []
    counts = Counter()
    for row in data:
        pts, r, w = row['P'], row['r'], row['mu']
        n = len(pts)
        counts[n] += 1
        if min(w) < 0 or sum(w) <= 0 or min(r) <= 0:
            raise ValueError('Invalid record')
        pairs = list(combinations(range(n), 2))
        d = {(i,j): mp.sqrt(mp.fsum((u-v)**2 for u,v in zip(pts[i],pts[j])))
             for i,j in pairs}
        factor = max(1, max(d[i,j]/(r[i]+r[j]) for i,j in pairs))
        num = mp.fsum(w[i]*w[j]*d[i,j]**2 for i,j in pairs)
        den = sum(w)*mp.fsum(wi*(ri*factor)**2 for wi,ri in zip(w,r))
        theta = mp.mpf(0)
        for i,j,k in combinations(range(n),3):
            sides = d[i,j], d[i,k], d[j,k]
            s = sum(sides)/2
            t = [s-a for a in sides]
            if min(t)>0:
                theta = max(theta, 3/(s*mp.fsum(1/a for a in t)))
        margin = 3*(n-2)*theta/n - (num/den-1)
        if not margin > 0:
            raise ArithmeticError('Recheck trial', row)
        margins.append(margin)
    print('Saved trials by number of sites:', sorted(counts.items()))
    print('Minimum margin over trial quotients:', mp.nstr(min(margins), 12))


def vertex_maps(n):
    """Full-rank sets of n tight pair constraints."""
    edges = np.array(list(combinations(range(n),2)))
    inc = np.eye(n)[edges].sum(axis=1)
    bases = []
    for ids in combinations(range(len(edges)),n):
        mat = inc[list(ids)]
        # Integer determinants. A nonzero one has magnitude at least 1.
        if abs(np.linalg.det(mat)) > 0.5:
            bases.append(np.linalg.inv(mat) @ np.eye(len(edges))[list(ids)])
    return np.array(bases), inc


def random_checks(n, count):
    bases, inc = vertex_maps(n)
    rng = np.random.default_rng(20261225+n)
    if count % 100:
        raise ValueError("Use multiples of 100")
    total = 0
    for start in range(0, count, 100):
        pts = rng.normal(size=(100,n,n-1))
        pts[:40] *= np.exp(rng.uniform(-3,3,(40,n,1)))
        pts[40:70] *= np.exp(rng.uniform(-3,3,(30,1,n-1)))
        simplex = np.eye(n)[:,:-1]+(np.sqrt(n)+1)/(n-1)*np.eye(n)[:,[-1]]
        pts[70:85] = simplex + pts[70:85]*np.exp(rng.uniform(-9,-1,(15,1,1)))
        ds = np.array([pdist(p) for p in pts])
        full = np.array([squareform(row) for row in ds])
        theta = np.zeros(100)
        for i,j,k in combinations(range(n),3):
            a,b,c = full[:,i,j], full[:,i,k], full[:,j,k]
            x,y,z = a+b-c, a+c-b, b+c-a
            if min(x.min(), y.min(), z.min()) <= 0:
                raise ArithmeticError("Degenerate random triangle")
            theta = np.maximum(theta, 3/((x+y+z)*(1/x+1/y+1/z)))
        radii = (ds @ bases.reshape(-1,len(ds[0])).T).reshape(100,-1,n)
        I,J = np.nonzero(((radii @ inc.T-ds[:,None,:])>=-1e-10).all(axis=2))
        total += len(I)
        r = radii[I,J]
        if len(set(I)) != 100 or not np.all(r>0):
            raise ArithmeticError("Check vertex enumeration")
        v = 1+3*(1-2/n)*theta[I]
        A = full[I]**2-v[:,None,None]*(r[:,:,None]**2+r[:,None,:]**2)
        # Any strictly positive maximum on the weight simplex is stationary
        # on its support. Each generic candidate solves A_S u = 1, u > 0.
        for size in range(3,n+1):
            for ids in combinations(range(n),size):
                B = A[:,ids,:][:,:,ids]
                sol = np.linalg.solve(B, np.ones((len(B),size,1)))
                if not np.isfinite(sol).all():
                    raise ArithmeticError("Nonfinite solution")
                hits = np.flatnonzero((sol>0).all(axis=(1,2)))
                if len(hits):
                    i = hits[0]
                    raise ValueError("Recheck at high precision", pts[I[i]], r[i], ids)
    print(n, 'sites,', count, 'configurations,', total, 'feasible bases, no violation')


if __name__ == '__main__':
    print('NumPy', np.__version__, 'SciPy', scipy.__version__, 'mpmath', mp.__version__)
    replay()
    for n, count in [(4,5000),(5,3000),(6,500)]:
        random_checks(n,count)
