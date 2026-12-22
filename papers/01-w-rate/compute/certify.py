# Rigorous (interval-arithmetic) evaluation of the level-1 and level-2 laser bounds for
# CW_2 = W (x) W at a fixed rational distribution. The laser bound holds at every feasible
# distribution, so a certified value at one rational point is a rigorous lower bound.
from mpmath import iv, mpf
iv.dps = 40
def log2(x): return iv.log(x)/iv.log(2)
def H(ps): return -sum(p*log2(p) for p in ps if p != 0)
F = lambda n,d: iv.mpf(n)/d
for label, omega in (("omega=9/4", F(9,4)), ("omega=2.371339", F(2371339,1000000))):
    tau = omega/3
    # level 1: b = 3/13
    b = F(3,13); a = F(1,3)-b
    v1 = H([2*a+b, 2*b, a]) + omega*b            # log2 V(CW_2), q = 2
    r1 = v1/(2*omega)
    # level 2: blocks 004 (a), 013 (b), 022 (c), 112 (d); 3a+6b+3c+3d = 1
    b, c, d = F(506,10000), F(852,10000), F(1386,10000)
    a = (1-6*b-3*c-3*d)/3
    assert a.a > 0
    q = 2
    P = [2*a+2*b+c, 2*b+2*d, 2*c+d, 2*b, a]
    V013 = tau*log2(2*q); V022 = tau*log2(q*q+2)
    V112 = F(2,3) + tau*log2(q) + log2(iv.mpf(q)**(3*tau)+2)/3
    v2 = H(P) + 6*b*V013 + 3*c*V022 + 3*d*V112   # log2 V(CW_2^{(x)2}) = log2 V(W^{(x)4})
    r2 = v2/(4*omega)
    base = H([F(1,3),F(2,3)])/omega
    print(label, " baseline", base.a, " level1 r(W) >=", r1.a, " level2 r(W) >=", r2.a)
