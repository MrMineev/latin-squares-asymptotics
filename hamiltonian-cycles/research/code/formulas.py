"""Closed-form quantities for H(K_n), n = 2m+1 (all logs natural)."""
from math import lgamma, log, pi, e

def lnfact(k): return lgamma(k + 1)
def lndfact_odd(k):  # ln k!! for odd k
    return sum(log(j) for j in range(1, k + 1, 2))

def ln_leading(n):   # (n/e^2)^{n^2/2}
    return n * n / 2 * (log(n) - 2)

def ln_bregman(n):   # rigorous upper bound: (1/m!) prod_{k=1}^m ((2k)!)^{n/(2k)} / 2
    m = (n - 1) // 2
    return -lnfact(m) + sum(n / (2 * k) * lnfact(2 * k) - log(2) for k in range(1, m + 1))

def ln_vdw(n):       # "independent cycles" baseline L(n) = ((n-1)!/2)^m (m!/m^m)^n / m!
    m = (n - 1) // 2
    return m * (lnfact(n - 1) - log(2)) + n * (lnfact(m) - m * log(m)) - lnfact(m)

def ln_F(n):         # sequential random-regular heuristic F(n)
    m = (n - 1) // 2
    return (-lnfact(m) + m * (lnfact(n - 1) + n - log(2) - n * log(n - 1))
            + n * (lndfact_odd(n - 2) + lnfact(m) - m * log(m)))

EXACT = {3: 1, 5: 6, 7: 960, 9: 40037760, 11: 905697107804160}

if __name__ == "__main__":
    print(" n   ln H        lnH-lead   lnBreg-lnH  lnH-L(n)   lnH-lnF")
    for n, H in EXACT.items():
        if n == 3: continue
        h = log(H)
        print(f"{n:2d} {h:11.5f} {h-ln_leading(n):10.4f} {ln_bregman(n)-h:10.4f} {h-ln_vdw(n):10.4f} {h-ln_F(n):9.4f}")
