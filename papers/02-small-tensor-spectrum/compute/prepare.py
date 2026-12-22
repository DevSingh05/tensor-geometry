"""Candidate generation only. No floating point result is a proof."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
from itertools import product, permutations
from math import log
import json
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.special import entr
from orbits import families
from cw_search import solve, triples, diff


def truncated(k,limit):
    run=dict(q=k,rho='2.25',limit=limit,mode='full',nodes={})
    prev={}
    for m in (1,2,4):
        if m>limit: break
        S=triples((k-1)*m); curr={}
        lengths=np.polynomial.polynomial.polypow(np.ones(k,dtype=int),m)
        for t in S:
            if t!=tuple(sorted(t)): continue
            if m==1: v=0.
            elif not t[0]: v=.75*log(int(lengths[t[1]]))
            else:
                sub=[u for u in prev if min(diff(t,u))>=0]; sub.sort()
                values=[prev[u]+prev[diff(t,u)] for u in sub]
                try:
                    v,node=solve(sub,values,t,'full')
                except ArithmeticError:
                    print('Interior fit stalled; using product law for',k,t)
                    labels=sorted({(i,a) for u in sub for i,a in enumerate(u)})
                    n=len(sub)
                    node=dict(labels=labels,factors=['1']*len(labels),probabilities=['1/'+str(n)]*n,support=sub)
                    v=sum(values)/n+sum(entr(sum(u[i]==a for u in sub)/n) for i,a in labels)/3
                run['nodes'][f'{m}:{t}']=node
            for u in permutations(t): curr[u]=v
        total,run['nodes'][f'{m}:top']=solve(S,[curr[t] for t in S],None,'full')
        print('truncated',k,'power',m,'candidate',total/log(2)/m/2.25,flush=True)
        prev=curr
    return run


def incidence(S,d):
    return np.array([[int(t[i]==j) for t in S] for i in range(3) for j in range(d)],float)


def witness(S,d):
    A=incidence(S,d)
    def H(z): return entr(A@z[:-1]).reshape(3,d).sum(axis=1)-z[-1]
    z=np.r_[np.ones(len(S))/len(S),0.]
    res=minimize(lambda y:-y[-1],z,method='SLSQP',bounds=[(0,1)]*len(S)+[(0,log(d)+1)],constraints=[{'type':'eq','fun':lambda y:y[:-1].sum()-1},{'type':'ineq','fun':H}],options={'ftol':1e-13,'maxiter':500})
    n=np.maximum(1,np.rint(res.x[:-1]*10**10)).astype(int); M=A@n
    C=-np.log(np.maximum(1,M)/n.sum()).reshape(3,d)
    W=np.array([[C[i,a] for i,a in enumerate(t)]+[-1] for t in S])
    dual=linprog([0,0,0,1],A_ub=W,b_ub=np.zeros(len(S)),A_eq=[[1,1,1,0]],b_eq=[1],bounds=(0,None))
    return {'counts':n.tolist(),'theta':np.rint(dual.x[:3]*10**9).astype(int).tolist()}


def find_face(S,target):
    A=incidence(S,3).T
    for axes in permutations(range(3)):
        for labels in product(list(permutations(range(3))),repeat=3):
            J={tuple(labels[i][t[axes[i]]] for i in range(3)) for t in target}
            if not J.issubset(S): continue
            B=np.array([t in J for t in S]); sol=linprog(np.zeros(9),A_ub=-A[~B],b_ub=-np.ones(sum(~B)),A_eq=A[B],b_eq=np.zeros(sum(B)),bounds=(None,None))
            if sol.success:
                return dict(axes=axes,labels=labels,weights=np.rint(sol.x*120).astype(int).tolist())
    return None


def supports():
    forms={r['id']:r for r in families()}; output={}
    for key,r in forms.items():
        S=r['support']; entry=witness(S,3)
        if not r['tight'] or key.startswith(('M22','M45')):
            for target in ['S4','N10','S3','N14','N08','N11']:
                data=find_face(S,forms[target]['support'])
                if data:
                    entry['face']=dict(data,target=target); break
            print(key,entry.get('face',{}).get('target'))
        output[key]=entry
    for q in (2,3):
        S=[(0,0,0)]+[(i,0,i) for i in range(1,q+1)]+[(0,i,i) for i in range(1,q+1)]
        output['A'+str(q)]=witness(S,q+1)
    with open('support_cert.json','w') as f: json.dump(output,f,indent=1)

if __name__=='__main__':
    supports()
    runs=[truncated(k,4 if k<=6 else 2) for k in range(4,9)]
    with open('truncated_cert.json','w') as f: json.dump(runs,f,indent=1)
