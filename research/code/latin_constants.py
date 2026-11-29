# Enclosures for the constants J and K1* of writeup/latin_squares.tex, Section "The constants",
# and a check of the Gurvits lower bound against the exact numbers of Latin squares.
# Upper Riemann sums: on each cell [a,b] every factor is replaced by a monotone upper bound.
# Floating point (numpy/scipy), so the enclosures are rigorous only up to rounding;
# the printed margins are far larger than the accumulated rounding error.
import numpy as np, math
from scipy.stats import poisson
from scipy import integrate

eps = lambda l: -np.expm1(-l)/l                      # (1-e^-l)/l, decreasing in l

def J_upper(delta=1e-6, T=1e5, r=5e-5):
    # J = int_0^1 ln E + int_1^inf (ln(l E) + 1/l),  E = eps^2 + (1-eps)^2/l
    g = np.exp(np.arange(math.log(delta), 0, r)); g = np.append(g, 1.0)
    a, b = g[:-1], g[1:]
    up1 = np.sum((b-a)*np.log(eps(a)**2 + (1-eps(b))**2/a))      # ln E <= 0 on [0,delta]
    g = np.exp(np.arange(0, math.log(T), r)); g = np.append(g, T)
    a, b = g[:-1], g[1:]
    h_up = 1 - 2*eps(b) + (1+b)*eps(a)**2                        # l E = 1 - 2 eps + (1+l) eps^2
    up2 = np.sum((b-a)*(np.log(h_up) + 1/a))
    tail = 1/T + 2*math.exp(-T)/T                                # phi <= 1/l^2 + 2e^-l/l
    return up1 + up2 + tail

def kappa0_inf(mu):                                  # E 1/((1+P)^2 (2+P)^2), P ~ Poisson(mu)
    Jm = int(mu + 40*math.sqrt(mu) + 60); j = np.arange(Jm+1)
    p = poisson.pmf(j, mu); f = 1/((1+j)**2*(2+j)**2)
    return float(np.sum(p*f) + f[-1]*max(0.0, 1-np.sum(p)) + 1e-18)

def K1_upper(delta=1e-6, T=200.0, r=2e-4):
    # K1* = int_0^inf b l kappa0, b = 1/E; kappa0 decreasing; tail by kappa0 <= l^-4 + 25 l^-5, b <= 1+l
    g = np.exp(np.arange(math.log(delta), math.log(T), r)); g = np.append(g, T)
    a, b = g[:-1], g[1:]
    E_low = eps(b)**2 + (1-eps(a))**2/b
    k = np.array([kappa0_inf(x) for x in a])
    head = delta**2/4                                # on [0,delta]: b <= 2, kappa0 <= 1/4
    tail = 1/T + 13/T**2 + 25/(3*T**3)
    return head + np.sum((b-a)*b*k/E_low) + tail

if __name__ == "__main__":
    Ju, K1u = J_upper(), K1_upper()
    E = lambda l: eps(l)**2 + (1-eps(l))**2/l
    Jq = integrate.quad(lambda l: math.log(E(l)), 0, 1)[0] + \
         integrate.quad(lambda l: math.log(l*E(l)) + 1/l, 1, np.inf, limit=500)[0]
    K1q = integrate.quad(lambda l: l*kappa0_inf(l)/E(l), 0, 200, limit=500)[0] + 1/200
    print(f"J  : quadrature {Jq:.5f}, certified upper bound {Ju:.5f}")
    print(f"K1*: quadrature {K1q:.5f}, certified upper bound {K1u:.5f}")
    print(f"K0* = ln 2pi + J <= {math.log(2*math.pi)+Ju:.5f}")
    print(f"Latin squares upper coefficient 3/2 + K0* <= {1.5+math.log(2*math.pi)+Ju:.4f}")
    print(f"1-factorizations coefficient (K0*+K1*)/2 - 3/4 <= {(math.log(2*math.pi)+Ju+K1u)/2-0.75:.4f}")
    # Gurvits lower bound: per >= d^n (d!/d^d) ((d-1)/d)^((d-1)(n-d)) for d-regular bipartite graphs
    L = [1,1,2,12,576,161280,812851200,61479419904000,108776032459082956800,
         5524751496156892842531225600,9982437658213039871725064756920320000,
         776966836171770144107444346734230682311065600000]
    for n in range(2, 12):
        gur = sum(n*math.log(d) + math.lgamma(d+1) - d*math.log(d)
                  + ((d-1)*(n-d)*math.log((d-1)/d) if d > 1 else 0) for d in range(1, n+1))
        vdw = 2*n*math.lgamma(n+1) - n*n*math.log(n)
        assert vdw <= gur + 1e-9 <= math.log(L[n]) + 1e-9
        print(f"n={n}: ln L_n={math.log(L[n]):.3f}  Gurvits product={gur:.3f}  van der Waerden={vdw:.3f}")
