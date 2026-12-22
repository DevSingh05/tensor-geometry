# Laser-method bounds for CW_q, used two ways:
#  (i) sanity: reproduce the classical omega bounds (CW 1990): q=6 first power 2.3872, square 2.3755
#  (ii) Theorem 5.2: fix omega = 9/4 and q = 2 (W (x) W has the block structure of CW_2), maximise
#       log2 V of CW_2^{(x)k}; then r(W) >= log2 V / (2k * omega)
import numpy as np
from scipy.optimize import minimize, brentq
lg=np.log2
def H(p):
    p=np.asarray(p,float); 
    if np.any(p< -1e-12): return -np.inf
    p=p[p>1e-15]; return float(-(p*lg(p)).sum())

# ---------- level 1 ----------
def logV1(b,q,w):           # 3a+3b=1
    a=1/3-b
    if a<0 or b<0: return -np.inf
    return H([2*a+b,2*b,a]) + w*b*lg(q)
def best1(q,w):
    bs=np.linspace(0,1/3,20001); vals=[logV1(b,q,w) for b in bs]; i=int(np.argmax(vals)); return vals[i],bs[i]
def omega1(q):
    return brentq(lambda w: best1(q,w)[0]-lg(q+2), 2.0, 3.0)

# ---------- level 2 (CW square, blocks 004,013,022,112) ----------
def logV2(x,q,w):
    b,c,d=x; a=(1-6*b-3*c-3*d)/3
    if min(a,b,c,d)< -1e-12: return -np.inf
    tau=w/3
    P=[2*a+2*b+c, 2*b+2*d, 2*c+d, 2*b, a]
    V013=tau*lg(2*q); V022=tau*lg(q*q+2)
    V112=2/3 + tau*lg(q) + lg(q**(3*tau)+2)/3   # CW 1990: V_112 >= 2^{2/3} q^tau (q^{3tau}+2)^{1/3}
    return H(P)+6*b*V013+3*c*V022+3*d*V112
def best2(q,w):
    best=(-np.inf,None)
    rng=np.random.default_rng(0)
    for _ in range(60):
        x0=rng.dirichlet([1,1,1,1])[:3]/3
        r=minimize(lambda x:-logV2(x,q,w),x0,method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-13,'maxiter':20000})
        if -r.fun>best[0]: best=(-r.fun,r.x)
    return best
def omega2(q):
    return brentq(lambda w: best2(q,w)[0]-2*lg(q+2), 2.0, 3.0)

if __name__=="__main__":
    print("sanity: q=6 level1 omega <=",round(omega1(6),5),"(CW 1990: 2.38719)")
    print("sanity: q=6 level2 omega <=",round(omega2(6),5),"(CW 1990: 2.375477)")
    w=9/4; h3=H([1/3,2/3])
    print("baseline (4/9)h(1/3) =",w and 4/9*h3)
    v,b=best1(2,w); print("level1 q=2 w=9/4: log2V(CW_2)=%.6f at b=%.5f  -> r(W) >= %.6f"%(v,b,v/(2*w)))
    v,x=best2(2,w); print("level2 q=2 w=9/4: log2V(CW_2^2)=%.6f at (b,c,d)=%s -> r(W) >= %.6f"%(v,np.round(x,6),v/(4*w)))
    print("upper bound 4/9 =",4/9)
    # unconditional versions with omega <= 2.371339 (Alman-Duan-VW-Xu-Xu-Zhou 2024)
    w=2.371339
    print("unconditional (omega<=2.371339): baseline h/w=%.6f, level1 %.6f, level2 %.6f"%(h3/w,best1(2,w)[0]/(2*w),best2(2,w)[0]/(4*w)))
