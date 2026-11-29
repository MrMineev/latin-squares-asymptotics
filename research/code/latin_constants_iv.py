# Interval-arithmetic (mpmath.iv, outward rounding) enclosures for the constants of
# writeup/latin_squares.tex: upper bounds for J and K1*, lower bound for I(theta).
# Every cell [a,b] uses monotonicity: eps(l)=(1-e^-l)/l is decreasing, kappa0 and E_inf are
# decreasing, beta_inf is increasing; E_inf is bounded below on a cell using eps only. Tail bounds are those of latin_constants.py / the paper.
# Runtime about 15 minutes. Output (2026-11-26): J <= 0.190861, K1* <= 1.321743, I(0.99) >= 0.271929,
# K0* <= 2.028738, 3/2+K0* <= 3.5288, (K0*+K1*)/2-3/4 <= 0.9253, 1+K0*-I(0.99)+0.0025 <= 2.7593.
from mpmath import iv, mp
import math
iv.dps = 30
def eps(l): return (1-iv.exp(-l))/l          # l an interval with tiny width (endpoint)
def P(x): return iv.mpf(x)
def grid(lo, hi, r):
    n = int(math.ceil(math.log(hi/lo)/r)); return [lo*(hi/lo)**(k/n) for k in range(n+1)]
def pois_terms(mu, Jm):                       # interval Poisson pmf for j=0..Jm
    t = iv.exp(-mu); out = [t]
    for j in range(1, Jm+1): t = t*mu/j; out.append(t)
    return out
def kappa0_up(mu):                            # upper bound of E 1/((1+P)^2(2+P)^2)
    Jm = int(mu + 12*math.sqrt(mu) + 40); p = pois_terms(P(mu), Jm)
    s = iv.mpf(0); tot = iv.mpf(0)
    for j, pj in enumerate(p): s += pj/((1+j)**2*(2+j)**2); tot += pj
    rest = 1 - tot.a                          # upper bound of the tail mass
    return (s + iv.mpf(max(0, rest))/((Jm+2)**2*(Jm+3)**2)).b
def beta_low(mu):                             # lower bound of E ln(1+P)
    Jm = int(mu + 12*math.sqrt(mu) + 40); p = pois_terms(P(mu), Jm)
    s = iv.mpf(0)
    for j, pj in enumerate(p): s += pj*iv.log(1+j)
    return s.a
def J_up(delta=1e-6, T=1e5, r=5e-5):
    tot = iv.mpf(0)
    g = grid(delta, 1.0, r)
    for a, b in zip(g, g[1:]):                # ln E <= ln(eps(a)^2+(1-eps(b))^2/a); [0,delta]: ln E<=0
        tot += (P(b)-P(a))*iv.log(eps(P(a))**2 + (1-eps(P(b)))**2/P(a))
    g = grid(1.0, T, r)
    for a, b in zip(g, g[1:]):
        h = 1 - 2*eps(P(b)) + (1+P(b))*eps(P(a))**2
        tot += (P(b)-P(a))*(iv.log(h) + 1/P(a))
    return (tot + 1/P(T) + 2*iv.exp(-P(T))/P(T)).b
def K1_up(delta=1e-6, T=200.0, r=2e-4):
    tot = P(delta)**2/4
    g = grid(delta, T, r)
    for a, b in zip(g, g[1:]):
        El = eps(P(b))**2 + (1-eps(P(a)))**2/P(b)
        tot += (P(b)-P(a))*P(b)*kappa0_up(a)/El
    return (tot + 1/P(T) + 13/P(T)**2 + 25/(3*P(T)**3)).b
def I_low(theta, n=40000):
    tot = iv.mpf(0)
    for k in range(n):
        a, b = theta*k/n, theta*(k+1)/n
        Eb = eps(P(b))**2 + ((1-eps(P(a)))**2/P(b) if a > 0 else 0)   # lower bound of E_inf on [a,b]
        tot += (P(b)-P(a))*(2*beta_low(a) + iv.log(Eb))
    return tot.a
if __name__ == "__main__":
    Ju, K1u, I99 = J_up(), K1_up(), I_low(0.99)
    K0 = (iv.log(2*iv.pi) + Ju).b
    print("J  <=", Ju); print("K1* <=", K1u); print("I(0.99) >=", I99); print("K0* <=", K0)
    print("3/2+K0* <=", 1.5+K0, "; (K0*+K1*)/2-3/4 <=", (K0+K1u)/2-0.75)
    print("1+K0*-I(0.99)+0.0025 <=", 1+K0-I99+0.0025)
