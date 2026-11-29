"""Driver: U3 >= int_{0.99}^{16} C3, U2 >= int_{16}^{64} C2 (rule F), ILOW <= int_{0.99}^{64} Phi_inf.
Coefficient of n ln n  <  1 + K0* - I(0.99) - ILOW + U3 + U2   (Theorem "transfer"),
with the interval-arithmetic values K0* <= 2.028738, I(0.99) >= 0.271929 of latin_constants_iv.py."""
import numpy as np, math, sys
from multiprocessing import Pool
from latin_two_step_rule_cert import Cbar2, Cbar3, Phi_low
TH,MID,LAM=0.99,16.0,64.0
def cells(a,b,h):
    n=int(round((b-a)/h)); return [(a+(b-a)*i/n, a+(b-a)*(i+1)/n) for i in range(n)]
def f3(c): v,e=Cbar3(*c); return (c[1]-c[0])*v*(1+1e-15), e
def f2(c): v,e=Cbar2(*c); return (c[1]-c[0])*v*(1+1e-15), e
def fp(c):  # a chunk of cells
    return math.fsum((b-a)*Phi_low(a,b)-1e-18 for a,b in c)
if __name__=="__main__":
    with Pool(8) as p:
        c=cells(TH,LAM,5e-5); ch=[c[i:i+2000] for i in range(0,len(c),2000)]
        ILOW=math.fsum(p.map(fp,ch))-1e-9; print("int_{0.99}^{64} Phi >=",ILOW,flush=True)
        r=p.map(f2,cells(MID,LAM,0.002),chunksize=8)
        U2=math.fsum(x[0] for x in r)*(1+1e-12); print("int_{16}^{64} C2 <=",U2,"max eps",max(x[1] for x in r),flush=True)
        r=p.map(f3,cells(TH,MID,0.001),chunksize=8)
        U3=math.fsum(x[0] for x in r)*(1+1e-12); print("int_{0.99}^{16} C3 <=",U3,"max eps",max(x[1] for x in r),flush=True)
    print("coefficient <=",1+2.028738-0.271929-ILOW+U3+U2)
    print("with Lambda=16 only: needs int_{0.99}^{16} Phi separately")
