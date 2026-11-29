"""Compare exact / Monte Carlo values of H(K_n) with the bounds and the conjectured formula.
Usage: python3 analyze.py [../data/mc_raw.txt]"""
import re, sys
from math import log, lgamma, pi, sqrt
from formulas import *

rows = [(n, log(H), 0.0, "exact") for n, H in EXACT.items() if n >= 5]
path = sys.argv[1] if len(sys.argv) > 1 else "../data/mc_raw.txt"
for line in open(path):
    mt = re.match(r"n=(\d+) samples=(\d+) zeros=\d+ lnH=([\d.]+) relSE=([\d.]+)", line)
    if mt: rows.append((int(mt[1]), float(mt[3]), float(mt[4]), f"MC, {mt[2]} samples"))

def asym(n):  # conjectured expansion without the constant term
    return n*n/2*(log(n)-2) - 0.75*n*log(n) + (1.5 + 0.75*log(2*pi))*n + 0.25*log(n)

print("| n | ln H(K_n) | rel. s.e. | source | ln Bregman - ln H | ln H - ln L | ln(H/F) | H/F |")
print("|---|---|---|---|---|---|---|---|")
from math import exp
for n, h, se, src in rows:
    r = h - ln_F(n)
    print(f"| {n} | {h:.4f} | {se:.4f} | {src} | {ln_bregman(n)-h:.3f} | {h-ln_vdw(n):.3f} | {r:.4f} | {exp(r):.4f} |")

print("\nln H - [n^2/2 (ln n - 2) - 3/4 n ln n + (3/2 + 3/4 ln 2pi) n + 1/4 ln n]:")
for n, h, se, src in rows: print(f"  n={n:2d}: {h-asym(n):.4f}")

# weighted fit ln(H/F) = a + b/n over n >= 9 (exact points get nominal weight 2e-3: the model, not the data, is uncertain there)
pts = [(n, h - ln_F(n), max(se, 2e-3)) for n, h, se, _ in rows if n >= 9]
Sw = sum(1/s**2 for _, _, s in pts); Sx = sum((1/n)/s**2 for n, _, s in pts)
Sxx = sum((1/n)**2/s**2 for n, _, s in pts); Sy = sum(y/s**2 for _, y, s in pts)
Sxy = sum(y/n/s**2 for n, y, s in pts)
det = Sw*Sxx - Sx*Sx
a = (Sy*Sxx - Sx*Sxy)/det; b = (Sw*Sxy - Sx*Sy)/det
print(f"\nfit ln(H/F) = a + b/n (n>=9): a={a:.4f} +- {sqrt(Sxx/det):.4f}, b={b:.3f} +- {sqrt(Sw/det):.3f}; kappa=e^a={exp(a):.4f}")

# slope check for the -3/4 n ln n term
print("\n(R(n+2)-R(n))/2 with R = ln H - n^2/2 (ln n - 2) + 3/4 n ln n; predicted 3/2 + 3/4 ln 2pi + 1/(4n):")
R = {n: h - ln_leading(n) + 0.75*n*log(n) for n, h, _, _ in rows}
for n in sorted(R):
    if n + 2 in R: print(f"  n={n:2d}: {(R[n+2]-R[n])/2:.3f}   predicted {1.5+0.75*log(2*pi)+0.25/(n+1):.3f}")

# per-step diagnostic: mean ln(count) at each step minus ln h(n,d)
def ln_h(n, d):
    G = log(d-1) + (d-2)/2*log((d-2)/d) if d > 2 else 0.0
    return lgamma(n) - log(2) + n*(1 + G - log(n-1))
print("\nper-step mean ln hc - ln h(n,d); the entry d=4 is ln(#ordered splittings into 2 HCs) - ln h(n,4) - ln h(n,2):")
for line in open(path):
    if line.startswith("n="): nn = int(line.split()[0][2:])
    if line.startswith("steps"):
        out = []
        for d, v in re.findall(r"d=(\d+):([\d.]+)", line):
            d = int(d); ref = ln_h(nn, d) + (ln_h(nn, 2) if d == 4 else 0)
            out.append(f"d={d}:{float(v)-ref:+.3f}")
        print(f"  n={nn}: " + " ".join(out))

# Side check of the same recipe on Latin squares: L_n vs e^{-n/2} (n!)^{3n} / (n^2)!
LAT = [1, 2, 12, 576, 161280, 812851200, 61479419904000, 108776032459082956800,
       5524751496156892842531225600, 9982437658213039871725064756920320000,
       776966836171770144107444346734230682311065600000]
print("\nLatin squares: ln L_n - ln[(n!)^{2n}/n^{n^2}]  |  ln L_n - ln[e^{-n/2} (n!)^{3n}/(n^2)!]")
for n, L in enumerate(LAT, 1):
    if n < 4: continue
    vdw = 2*n*lgamma(n+1) - n*n*log(n)
    seq = -n/2 + 3*n*lgamma(n+1) - lgamma(n*n+1)
    print(f"  n={n:2d}: {log(L)-vdw:8.4f}   {log(L)-seq:8.4f}")
