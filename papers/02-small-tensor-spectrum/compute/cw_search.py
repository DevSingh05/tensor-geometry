"""Numerical search only. Certificates can be checked independently by cw_verify.py."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
from fractions import Fraction as F
from itertools import permutations
from math import log
import json
import numpy as np
from scipy.optimize import least_squares
from scipy.special import softmax
import sympy as sp

CASES = [(q, '2.25', 8) for q in (*range(1,9),16)]


def triples(n):
    return [(a,b,n-a-b) for a in range(n+1) for b in range(n-a+1)]


def diff(t,s):
    return tuple(x-y for x,y in zip(t,s))


def features(S, target):
    # Identify coordinate labels related by permutations fixing the parent,
    # or by exchanging its two halves. A is still the full incidence matrix.
    labels = sorted({(i,s[i]) for s in S for i in range(3)})
    A = np.array([[int(s[i]==x) for s in S] for i,x in labels])
    def key(i,x):
        return (target[i],min(x,target[i]-x)) if target else (0,x)
    keys = [key(*l) for l in labels]
    B = np.array([[int(k==u) for u in sorted(set(keys))] for k in keys])
    X = A.T @ B
    _,sv,vt = np.linalg.svd(X-X.mean(0),full_matrices=False)
    U = B @ vt[sv>1e-9].T
    return labels,A,U


def rational_pair(A,theta,p,mode,labels,S,target):
    # Evaluate each factor once to avoid last-bit differences from BLAS.
    tied = {}
    factors = []
    for (i,x),val in zip(labels,np.exp(theta)):
        key = (target[i],min(x,target[i]-x)) if target else (0,x)
        factors.append(tied.setdefault(key,F(format(val,'.16g'))))
    weights = [np.prod([factors[j] for j in np.flatnonzero(col)]) for col in A.T]
    Z = sum(weights)
    q = [w/Z for w in weights]
    if mode=='B':
        return factors,q
    # Perturb Q within the rational kernel of the marginal map. Reduce to
    # identical (q,p) slots first to preserve all requested symmetries.
    groups = {}
    perms = [u for u in permutations(range(3)) if not target or tuple(target[i] for i in u)==target]
    for j,s in enumerate(S):
        pair = (s,diff(target,s)) if target else (s,)
        key = min(tuple(t[i] for i in u) for u in perms for t in pair)
        groups.setdefault(key,[]).append(j)
    ids = list(groups.values())
    M = sp.Matrix(np.column_stack([A[:,g].sum(1) for g in ids]).tolist())
    R,piv = M.rref()
    free = sorted(set(range(len(ids)))-set(piv))
    h = [F(0)]*len(ids)
    for k in free:
        j = ids[k][0]
        h[k] = F(format(p[j]-float(q[j]),'.16g'))
    for r,k in enumerate(piv):
        h[k] = -sum((F(R[r,l])*h[l] for l in free),F(0))
    out = q.copy()
    for g,delta in zip(ids,h):
        for j in g:
            out[j] += delta
    if min(out)<=0 or np.max(np.abs(np.array(out,float)-p))>1e-11:
        raise ArithmeticError('Rational correction too large')
    return factors,out


def solve(S,values,target,mode):
    labels,A,U = features(S,target)
    v = np.array(values)
    X = A.T @ U
    # Work in nats. For B set the conditional expectations of the
    # objective gradient equal; for full match the tilted marginals.
    def equations(z,details=False):
        theta = U @ z
        logits = X @ z
        q = softmax(logits)
        m = A @ q
        g = v - A.T @ np.log(m)/3
        if mode=='B':
            p = q
            res = A @ (q*g) / m - q@g
        else:
            p = softmax(logits+g)
            res = np.log(A@p)-np.log(m)
        if details:
            return theta,p,q,res
        return res
    # At v0, the uniform distribution makes g=0. Continue this interior
    # solution to avoid spurious near-roots on lower dimensional faces.
    v0 = A.T @ np.log(A.mean(axis=1))/3
    z = np.zeros(X.shape[1])
    for t in np.linspace(0,1,13)[1:]:
        v = (1-t)*v0 + t*np.asarray(values)
        fit = least_squares(equations,z,jac='3-point',method='lm',
                            ftol=1e-13,gtol=1e-13,xtol=1e-13,max_nfev=100)
        z = fit.x
        if max(abs(equations(z)))>1e-8 or max(abs(z))>100:
            raise ArithmeticError((target,mode,t,z))
    theta,p,q,res = equations(fit.x,True)
    err = float(max(abs(res)))
    if err>1e-9:
        raise ArithmeticError((target,mode,err,fit.message))
    factors,point = rational_pair(A,theta,p,mode,labels,S,target)
    node = {'labels':labels,'factors':list(map(str,factors)),'support':S,
            'probabilities':list(map(str,point)), 'residual_nats':err}
    a = A@p
    return p@v - a@np.log(a)/3 - p@np.log(p/q),node


def generate(q,rho,limit,mode):
    tau = float(F(rho)/3)
    run = dict(q=q,rho=rho,limit=limit,mode=mode,nodes={})
    previous = {}
    m = 1
    while m<=limit:
        S = triples(2*m)
        coeff = np.polynomial.polynomial.polypow(np.array([1,q,1],dtype=int),m)
        curr = {}
        for t in S:
            if t!=tuple(sorted(t)):
                continue
            if not t[0]:
                curr[t] = tau*log(int(coeff[t[1]]))
                continue
            sub = [s for s in triples(m) if min(diff(t,s))>=0]
            vals = [previous[tuple(sorted(s))]+previous[tuple(sorted(diff(t,s)))] for s in sub]
            curr[t],run['nodes'][f'{m}:{t}'] = solve(sub,vals,t,mode)
        total,run['nodes'][f'{m}:top'] = solve(S,[curr[tuple(sorted(s))] for s in S],None,mode)
        print(mode,q,rho,m,'log2',total/log(2),'normalized',total/log(2)/(2*m*float(rho)),flush=True)
        previous = curr
        m *= 2
    return run


def build():
    runs = [generate(*c,'full') for c in CASES]
    with open('cw_certificates.json','w') as f:
        json.dump(runs,f,indent=1)


if __name__=='__main__':
    build()
