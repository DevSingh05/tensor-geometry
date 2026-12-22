"""Regenerate catalogue.csv and the three *-rows.tex files. Run without -O.
Works from any directory, also under python -I. Search routines are never imported."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE)
import csv, json
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from flint import arb
from cw_verify import B, log, entropy, verify, check
from orbits import families
if not __debug__: raise RuntimeError('Run without -O')
omega=B('9/4')
rows={}
enclosures={}


def lg(n):
    return arb(n.bit_length()-1) if n>0 and n&(n-1)==0 else log(n)


def dec(v,upper=False,places=10):
    a=arb(v)*10**places
    n=int((a.upper().ceil() if upper else a.lower().floor()).unique_fmpz())
    assert n>=0
    return f'{n//10**places}.{n%10**places:0{places}d}'


def add(key,group,name,lo,hi,lower,upper,exact=False,dep='S',br='',tight='',fmt='',rank='',subrank=''):
    assert key not in rows
    enclosures[key]=(lo,hi)
    a=dec(lo); b=dec(hi,True); width=F(b)-F(a)
    assert width>=0 and (not exact or width<=F(2,10**10)),(key,a,b)
    gap=0 if exact else int(width*10**10)
    rows[key]=dict(id=key,family=group,tensor=name,format=fmt,border_rank=str(br),tight=str(tight),
        status='exact' if exact else 'bounds',input=dep,lower=a,upper=b,gap=f'{gap//10**10}.{gap%10**10:010}',
        lower_method=lower,upper_method=upper,asymptotic_rank=str(rank),asymptotic_subrank=str(subrank))


def support(S,d,w):
    n=w['counts']; z=w['theta']
    assert len(n)==len(S) and all(type(x)==int and x>0 for x in n)
    assert len(z)==3 and all(type(x)==int and x>=0 for x in z) and sum(z)>0
    P=[F(x,sum(n)) for x in n]; weights=[B(F(x,sum(z))) for x in z]
    M=[[sum(p for p,t in zip(P,S) if t[i]==j) for j in range(d)] for i in range(3)]
    assert all(sum(m)==1 and min(m)>0 for m in M)
    L=min(entropy(m).lower() for m in M)/omega
    U=max((-sum(weights[i]*log(B(M[i][j])) for i,j in enumerate(t))).upper() for t in S)/2
    return L,U


def face(S,data,target):
    axes,lab,w=data['axes'],data['labels'],data['weights']
    assert all(sorted(a)==[0,1,2] for a in [axes,*lab]) and len(w)==9 and all(type(a)==int for a in w)
    cost={t:sum(w[3*i+j] for i,j in enumerate(t)) for t in S}
    assert {t for t in S if cost[t]==min(cost.values())}=={tuple(lab[i][t[axes[i]]] for i in range(3)) for t in target}


def strongest(opts,lower):
    return (max if lower else min)(opts,key=lambda p:p[0].lower() if lower else p[0].upper())


def algebra_and_orbits():
    big=verify(); W=big[2][8]/2
    with open('support_cert.json') as f: support_data=json.load(f)
    with open('truncated_cert.json') as f: curves={r['q']:check(r,True) for r in json.load(f)}
    assert set(curves)==set(range(4,9))
    for q in big:
        l=lg(q); t=(arb(q*q+32).sqrt()-q)/8
        qu=(log(1+q*t+t*t)-2*log(t)/3)/2
        upper,method=strongest([(lg(q+2)/omega,'border'),(qu,'degree tilt')],False)
        lower,how=strongest([(v,'laser m='+str(m)) for m,v in big[q].items()]+[(W+l/3,'pair transfer')],True)
        add('CW'+str(q),'big CW',f'CW({q})',lower,upper,how,method,br=q+2,rank=q+2,fmt=f'{q+2}^3')
        cap=(entropy([F(1,3),F(2,3)])+2*l/3)/2
        upper,method=strongest([(lg(2 if q==1 else q+2)/omega,'border'),(cap,'binary support')],False)
        add('little'+str(q),'small cw',f'cw({q})',W+l/3,upper,'pair transfer',method,fmt=f'{q+1}^3')
    for key,name,dim,br in [('unit','pure',1,1),('pair','biseparable (three orientations)',2,2)]:
        add(key,'binary',name,0,0,'unit','cut',True,'none',br,True,'2^3 ambient',dim,1)
    add('D2','binary','diagonal',1/omega,1/omega,'diagonal','rank',True,'S',2,True,'2^3',2,2)
    add('W','binary','W',W,1/omega,'CW2/2','border',br=2,tight=True,fmt='2^3',rank=2)
    add('dual2','algebra','C[x,y]/(x^2,y^2)',2*W,2/omega,'W square','border',br=4,rank=4)
    add('null','algebra','zero multiplication',0,0,'convention','convention',True,'none',0,rank=0,subrank=0)
    for k in range(2,9):
        L=W if k==2 else big[1][8] if k==3 else max(curves[k].values())
        add('tr'+str(k),'truncated',f'C[x]/x^{k}',L,lg(k)/omega,'laser','smoothing',br=k,tight=True,fmt=f'{k}^3',rank=k)
    for q in [2,3,4,5,6,7,8,16,32,64,256]:
        if q<4:
            S=[(0,0,0)]+[(i,0,i) for i in range(1,q+1)]+[(0,i,i) for i in range(1,q+1)]
            L,U=support(S,q+1,support_data[f'A{q}'])
            L,how=strongest([(L,'tight'),(lg(q)/2,'partial sum')],True)
            U,why=strongest([(U,'quantum'),(lg(q+1)/omega,'smoothing')],False)
        else:
            L=U=B('1/2')+lg(q)/4; how='shared leg'; why='quantum'
        add('A'+str(q),'radical',f'square-zero radical {q}',L,U,how,why,q>=4,'none' if q>=4 else 'S',q+1,True,f'{q+1}^3',q+1,f'2*sqrt({q})' if q>=4 else '')
        if q>=4:
            assert L*omega<lg(q+1)
            add('Str'+str(q),'partial sum',f'Strassen({q})',L,U,how,why,True,'none',fmt=f'{q+1}x{q+1}x{q}',subrank=f'2*sqrt({q})')
    faces={'N08':log(1+(omega*W*arb(2).log()).exp())/omega,'N10':big[1][8],
           'S4':W+B(1)/3,'N14':support([(0,0,0),(1,0,1),(2,0,2),(0,1,1),(0,2,2)],3,support_data['A2'])[0]}
    forms={r['id']:r for r in families()}
    assert len(forms)==31
    for key,r in forms.items():
        S=r['support']; data=support_data[key]; T=r['tight']; br=r['br']
        L,U=support(S,3,data); lower=[(W,'W degeneration')]; upper=[(U,'quantum'),(lg(3)/2,'cut'),(lg(br)/omega,'border')]
        if T: lower.append((L,'tight'))
        if 'face' in data:
            target=data['face']['target']; face(S,data['face'],forms[target]['support'])
            lower.append((faces[target],'face '+('six' if target=='S4' else target)))
        if key in faces: lower.append((faces[key],'special'))
        if key.startswith('S2'): lower.append((faces['S4'],'six'))
        L,how=strongest(lower,True); U,why=strongest(upper,False)
        if key.startswith('M3'):
            weights={t:(t[1]==2)+(t[2]==2)-2*(t[0]==2) for t in S}
            assert min(weights.values())==0 and {t for t in S if weights[t]==0}==set(forms['S3']['support'])
            L=lg(3)/omega; how='diagonal'
        if key=='S3': L=U=lg(3)/omega; how=why='diagonal'
        add(key,'qutrit',r['name'],L,U,how,why,key=='S3','S',br,T,'3^3')
    for d in range(2,6):
        for j in range(1,3*(d-1)//2+1):
            if j<=d-1: ref='W' if j==1 else 'tr'+str(j+1)
            elif d==3 and j==3: ref='M22e'
            else: ref=None
            if ref:
                L,U=enclosures[ref]; how=why=ref
            else:
                S=[t for t in product(range(d),repeat=3) if sum(t)==j]
                L,U=support(S,d,dict(counts=[1]*len(S),theta=[1]*3)); how='uniform tight';why='quantum'
            add(f'G{d}w{j}','Dicke',f'3 groups of {d-1} bits, weight {j}',L,U,how,why,tight=True)


def psi_signed(u):
    a,b,c=sorted(u,reverse=True)
    if c<=0 or c*(a+b)<=a*b: return a+b
    return (a*b+b*c+c*a)**2/(4*a*b*c)


def inverse(h,x):
    lo=F(0); hi=F(h+max(x)+1)
    for _ in range(80):
        m=(lo+hi)/2
        if psi_signed([m-a for a in x])<=h: lo=m
        else: hi=m
    assert psi_signed([lo-a for a in x])<=h<=psi_signed([hi-a for a in x])
    return B(lo).union(B(hi))


def exact_examples():
    for a,b,c in combinations_with_replacement(range(1,6),3):
        v=lg(a*b)/2
        add(f'R{a}{b}{c}','rectangle',f'M({a},{b},{c})',v,v,'two cuts','cut',True,'none',tight=True,fmt=f'{b*c}x{a*c}x{a*b}',subrank=a*b)
    for m in range(1,7):
        seq=[]
        for j in range(m+1):
            h=2*(m-j); x=[j,m+j,m+j]; cuts=[h+sum(x)-a for a in x]
            assert cuts==[4*m,3*m,3*m] and psi_signed(list(map(F,x)))+h==4*m
            v=inverse(h,x)
            if 2*j>=m: assert v.contains(B(3*m)/2); v=B(3*m)/2
            else: assert v<B(3*m)/2
            if m==1 and j==0: assert v.contains((7+2*arb(10).sqrt())/9)
            if j and 2*(j-1)<m: assert seq[-1]<v
            seq.append(v)
            add(f'T{m}j{j}','separation',f'T({m},{j})',v,v,'inverse','inverse',True,'R',tight=True,fmt='x'.join(str(2**a) for a in cuts),rank=2**(4*m),subrank=2**(3*m))
    for key,x,h in [('pathGHZ',[0,1,1],1),('wireGHZ',[0,0,1],3),('triangleGHZ',[1,1,1],1),('skewGHZ',[1,2,3],6)]:
        v=inverse(h,x);add(key,'hypergraph',f'dyadic edges {x}, GHZ log {h}',v,v,'inverse','inverse',True,'R',tight=True)
    for key,degrees in {'C3':[1]*3,'C4':[1]*4,'S_3':[1,1,2],'D8':[1]*4+[2],'Q8':[1]*4+[2],'A4':[1]*3+[3],'S_4':[1,1,2,3,3],'A5':[1,3,3,4,5]}.items():
        z=sum(arb(a)**omega for a in degrees);v=log(z)/omega
        add('grp'+key,'group',key,v,v,'Wedderburn','tripod',True,'S',fmt=f'{sum(i*i for i in degrees)}^3',rank='sum d_i^(9/4)',subrank=sum(i*i for i in degrees))
    for b in [2,3,4,8,16]:
        v=lg(3)/omega+lg(b)/3
        add(f'wire{b}','sum',f'three orientations of pairing {b}',v,v,'balance','tripod',True,'S')


def render():
    with open('catalogue.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(next(iter(rows.values()))));w.writeheader();w.writerows(rows.values())
    lists={'orbit':[k for k,v in rows.items() if v['family']=='qutrit'],
           'laser':['W','dual2']+[f'tr{k}' for k in range(2,9)]+[p+str(i) for i in (*range(1,9),16) for p in ('little','CW')],
           'examples':['T1j0','T1j1','T4j0','T4j1','T4j2','pathGHZ','wireGHZ','triangleGHZ','skewGHZ','A2','A3','A4','A8','A16','A64','grpS_3','grpD8','grpA4','grpS_4','grpA5','wire2','wire16','G4w4','G5w6']}
    for name,keys in lists.items():
        with open(name+'-rows.tex','w') as f:
            for k in keys:
                r=rows[k]; prefix=[k.replace('_',r'\_')]
                if name=='orbit':prefix += [r['border_rank'],'yes' if r['tight']=='True' else 'no']
                prefix += [r['lower'],r['upper'],r['gap'],r['lower_method'],r['upper_method']]
                print(' & '.join(prefix)+r' \\',file=f)
    with open('catalogue.csv') as f: assert list(csv.DictReader(f))==list(rows.values())
    print('Validated rows:',len(rows),'exact:',sum(r['status']=='exact' for r in rows.values()))


if __name__=='__main__':
    algebra_and_orbits(); exact_examples(); render()
