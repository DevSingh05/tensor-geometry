"""Check stored CW certificates with exact marginals and Arb. No optimizer needed."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
from fractions import Fraction as F
from math import prod, comb
from itertools import permutations
import json
from flint import arb, ctx
ctx.prec=256


def B(x):
    a=F(x)
    return arb(a.numerator)/a.denominator


def log(x):
    return arb(x).log()/arb(2).log()


def entropy(P):
    return -sum(B(p)*log(B(p)) for p in P if p)


def simplex(n,cap):
    return [(i,j,n-i-j) for i in range(cap+1) for j in range(cap+1) if 0<=n-i-j<=cap]


def score(node,S,V):
    assert list(map(tuple,node['support']))==S
    labels=sorted({(i,x) for s in S for i,x in enumerate(s)})
    assert labels==list(map(tuple,node['labels']))
    factors=dict(zip(labels,map(F,node['factors']),strict=True))
    assert min(factors.values())>0
    u=[prod(factors[i,x] for i,x in enumerate(s)) for s in S]
    Q=[w/sum(u) for w in u]
    P=list(map(F,node['probabilities']))
    assert len(P)==len(S) and min(P)>0 and sum(P)==1
    M=[]
    for i,x in labels:
        I=[k for k,s in enumerate(S) if s[i]==x]
        M.append(sum(P[k] for k in I))
        assert M[-1]==sum(Q[k] for k in I)
    return entropy(M)/3+sum(B(p)*v for p,v in zip(P,V,strict=True))-sum(B(p)*log(B(p/q)) for p,q in zip(P,Q))


def check(run,truncated=False):
    q=run['q']; nodes=run['nodes']; used=set(); results={}
    assert run['mode']=='full' and run['rho']=='2.25' and run['limit'] in (2,4,8)
    prev={}
    for m in [1,2,4,8]:
        if m>run['limit']: break
        degree=(q-1)*m if truncated else 2*m
        S=simplex(degree,degree); curr={}
        for t in S:
            if t!=tuple(sorted(t)): continue
            if truncated and m==1:
                v=arb(0)
            elif t[0]==0:
                b=t[1]
                if truncated:
                    length=sum((-1)**j*comb(m,j)*comb(m-1+b-q*j,m-1) for j in range(b//q+1))
                    v=B('3/4')*log(length)
                else:
                    length=sum(comb(m,j)*comb(m-j,b-2*j)*q**(b-2*j) for j in range(b//2+1))
                    if q==2: assert length==comb(2*m,b)
                    v=B('3/4')*log(length)
            else:
                key=f'{m}:{t}'; used.add(key)
                sub=sorted(s for s in prev if all(a<=b for a,b in zip(s,t)))
                vals=[prev[s]+prev[tuple(b-a for a,b in zip(s,t))] for s in sub]
                v=score(nodes[key],sub,vals)
            for u in permutations(t): curr[u]=v
        key=f'{m}:top'; used.add(key)
        results[m]=score(nodes[key],S,[curr[t] for t in S])/m/B('9/4')
        prev=curr
    assert used==set(nodes)
    return results


def verify():
    assert __debug__, 'never run with -O'
    with open('cw_certificates.json') as f: runs=json.load(f)
    assert [r['q'] for r in runs]==[*range(1,9),16]
    big={r['q']:check(r) for r in runs}
    assert big[2][8]/2>B('0.427104823989094') and big[2][8]/2<B('0.427105')
    return big

if __name__=='__main__':
    print(verify())
