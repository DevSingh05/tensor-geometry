"""Stand-alone verifier: only nonstandard dependency is python-flint.
Run from the directory containing cw_certificates.json. No floating-point
optimizer output other than the rational witnesses enters the proof.
"""
import csv
import json
from fractions import Fraction as F
from itertools import product, permutations
from math import comb, prod
from flint import arb, ctx, fmpq_mat, arb_mat

ctx.prec = 256
LN2 = arb(2).log()
CASES = [(2,'2.25',8),(2,'2.371339',8),(6,'2.3754770',2),
         (5,'2.3729269',4),(5,'2.3728642',8)]


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def ball(q):
    return arb(q.numerator)/q.denominator


def fixed(n,d):
    return ('-' if n<0 else '') + str(abs(n)//10**d) + '.' + str(abs(n)%10**d).zfill(d)


def floorstr(x,d=15):
    n = int((x*10**d).lower().floor().unique_fmpz())
    return fixed(n,d)


def ceilstr(x,d=15):
    return fixed(-int((-x*10**d).lower().floor().unique_fmpz()),d)


def simplex(n):
    return [s for s in product(range(n+1),repeat=3) if sum(s)==n]


def edge(q,m,b):
    # Coefficient of X^b in (1+qX+X^2)^m for b<=m.
    return sum(comb(m,j)*comb(m-j,b-2*j)*q**(b-2*j) for j in range(b//2+1))


def get_pair(node,S,mode):
    require(list(map(tuple,node['support']))==S,'support mismatch')
    labels = sorted({(i,x) for s in S for i,x in enumerate(s)})
    require(list(map(tuple,node['labels']))==labels,'label mismatch')
    f = dict(zip(labels,map(F,node['factors']),strict=True))
    require(min(f.values())>0,'nonpositive factor')
    w = [prod(f[i,x] for i,x in enumerate(s)) for s in S]
    Z = sum(w)
    Q = [x/Z for x in w]
    P = list(map(F,node['probabilities']))
    require(len(P)==len(S) and min(P)>0 and sum(P)==1,'invalid P')
    if mode=='B':
        require(P==Q,'Algorithm B requires P=Q')
    M = {}
    for i,x in labels:
        J = [j for j,s in enumerate(S) if s[i]==x]
        M[i,x] = sum(P[j] for j in J)
        require(M[i,x]==sum(Q[j] for j in J),'incompatible P and Q')
    return P,Q,M


def check_spectrum(S,Q,M):
    # On the weighted row space of A prove the marginal operator's
    # squared singular values are > 2/5. R consists of independent rows.
    A = [[int(s[i]==x) for s in S] for i,x in M]
    echelon,rank = fmpq_mat(A).transpose().rref()
    piv = [next(j for j in range(len(A)) if echelon[i,j]!=0) for i in range(rank)]
    R = arb_mat([A[j] for j in piv])
    RQ = arb_mat([[x*ball(a) for x,a in zip(A[j],Q)] for j in piv])
    T = RQ * arb_mat(A).transpose()
    L = arb_mat([[T[i,j]/ball(a) for j,a in enumerate(M.values())] for i in range(rank)])
    C = L*T.transpose() - (RQ*R.transpose())*(arb(2)/5)
    # Interval LDL^T with Sylvester criterion, lower triangle only.
    for k in range(rank):
        require(C[k,k]>0,'spectral check failed')
        for i in range(k+1,rank):
            factor = C[i,k]/C[k,k]
            for j in range(k+1,i+1):
                C[i,j] = C[i,j]-factor*C[j,k]


def check_optimality(S,P,Q,M,g):
    # g in nats is the gradient up to an additive constant. These tests
    # concern the recursive objective, never an upper bound on true value.
    if P==Q and all(abs(x-g[0])<arb('1e-12') for x in g):
        return 'global tangent'
    require(min(Q)>F(4,10**12),'local radius too large')
    require(all(F(96,100)<p/q<F(106,100) for p,q in zip(P,Q)),'ratio outside range')
    check_spectrum(S,Q,M)
    mean = sum(ball(q)*x for q,x in zip(Q,g))
    var = sum(ball(q)*(x-mean)**2 for q,x in zip(Q,g))
    require(var<arb('1e-24'),'weighted gradient too large')
    return 'local ball'


def evaluate(run, node_check=None):
    q,rho,limit,mode = (run[k] for k in ('q','rho','limit','mode'))
    r = ball(F(rho))
    tau = r/3
    nodes = run['nodes']
    summary,blocks,distributions = [],[],[]
    used = set()
    previous = {}
    for m in (1,2,4,8):
        if m>limit:
            break
        base = dict(q=q,rho=rho,mode=mode,m=m)
        def score(name,S,v):
            key = f'{m}:{name}'
            used.add(key)
            P,Q,M = get_pair(nodes[key],S,mode)
            logM = {k:ball(x).log() for k,x in M.items()}
            h = -sum(ball(x)*logM[k] for k,x in M.items())/3
            logratio = [ball(p/a).log() for p,a in zip(P,Q)]
            loss = sum(ball(p)*d for p,d in zip(P,logratio))
            val = h + sum(ball(p)*y for p,y in zip(P,v,strict=True)) - loss
            g = [y-d-sum(logM[k] for k in enumerate(s))/3 for y,d,s in zip(v,logratio,S)]
            if node_check is not None:
                node_check(key,S,P,Q,M,g)
            test = check_optimality(S,P,Q,M,g) if mode=='full' and q==2 else 'feasible'
            blocks.append(dict(**base,node=name,log2_lo=floorstr(val/LN2),log2_hi=ceilstr(val/LN2),
                               gamma_lo=floorstr(loss/LN2,18),gamma_hi=ceilstr(loss/LN2,18),check=test))
            for s,p,a,y in zip(S,P,Q,v):
                distributions.append(dict(**base,node=name,i=s[0],j=s[1],k=s[2],
                    P=floorstr(ball(p),18),Pmax=floorstr(ball(a),18),child_log2_lo=floorstr(y/LN2)))
            return val,loss
        curr = {}
        for t in simplex(2*m):
            if t!=tuple(sorted(t)):
                continue
            if t[0]==0:
                val = tau*arb(edge(q,m,t[1])).log()
                blocks.append(dict(**base,node=str(t),log2_lo=floorstr(val/LN2),log2_hi=ceilstr(val/LN2),
                                   gamma_lo='0',gamma_hi='0',check='edge'))
            else:
                S = [s for s in previous if all(x<=a for x,a in zip(s,t))]
                S.sort()
                v = [previous[s]+previous[tuple(a-x for a,x in zip(t,s))] for s in S]
                val,_ = score(str(t),S,v)
                if m==2:
                    exact = (2*LN2+r*arb(q).log()+((r*arb(q).log()).exp()+2).log())/3
                    require(abs(val-exact)<arb('1e-24'),'112 analytic crosscheck')
            for u in permutations(t):
                curr[u] = val
        all_s = simplex(2*m)
        total,loss = score('top',all_s,[curr[s] for s in all_s])
        L = total/LN2
        rate = L/(2*m*r)
        margin = total.exp()-(q+2)**m
        if q!=2 and m==limit:
            require(margin>0,'failed rank threshold')
        summary.append(dict(**base,log2_lo=floorstr(L),log2_hi=ceilstr(L),
            rate_lo=floorstr(rate) if q==2 else '',rate_hi=ceilstr(rate) if q==2 else '',
            log2_floor6=floorstr(L,6),rate_floor6=floorstr(rate,6) if q==2 else '',
            gamma_top_lo=floorstr(loss/LN2,18),gamma_top_hi=ceilstr(loss/LN2,18),
            V_minus_rank_lo=floorstr(margin,12),target=(q==2 or m==limit)))
        previous = curr
    require(set(nodes)==used,'unexpected certificate nodes')
    return summary,blocks,distributions


def verify(path='cw_certificates.json',export=True):
    with open(path) as f:
        runs = json.load(f)
    require([(a['q'],a['rho'],a['limit'],a['mode']) for a in runs]==
            [(*case,mode) for case in CASES for mode in ('B','full')],'case list')
    tables = [[],[],[]]
    for run in runs:
        for table,rows in zip(tables,evaluate(run)):
            table.extend(rows)
    orbits = []
    for a in runs:
        if a['q']!=2 or a['mode']!='full':
            continue
        for m in (2,4,8):
            S = simplex(2*m)
            P,Q,_ = get_pair(a['nodes'][f'{m}:top'],S,'full')
            for j,s in enumerate(S):
                if s!=tuple(sorted(s)):
                    continue
                orbit = set(permutations(s))
                require(all((P[S.index(u)],Q[S.index(u)])==(P[j],Q[j]) for u in orbit),'orbit mismatch')
                orbits.append(dict(rho=a['rho'],m=m,i=s[0],j=s[1],k=s[2],multiplicity=len(orbit),
                                   P=floorstr(ball(P[j]),16),Pmax=floorstr(ball(Q[j]),16)))
    if export:
        for name,table in zip(('results','blocks','distributions','top_orbits'),tables+[orbits]):
            with open('cw_'+name+'.csv','w',newline='') as f:
                writer = csv.DictWriter(f,fieldnames=list(table[0]))
                writer.writeheader()
                writer.writerows(table)
    return tables


if __name__=='__main__':
    for row in verify()[0]:
        if row['target']:
            print(*[row[k] for k in ('q','rho','mode','m','log2_lo','rate_lo','V_minus_rank_lo')])
