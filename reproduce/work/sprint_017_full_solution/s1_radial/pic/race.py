"""race.py: test of the curved form of condition 1 with cpic14b. Setting (own, not the paper's): L 30, R 5 (R/L 1/6), Tem .2, Ti .01, J 1, mi 1836, nui = 1.5 cs/L (K 2.25)."""
import math,re
cs=1/math.sqrt(1836);L=30.;R=5.;nui=1.5*cs/L
def line(name,d,nul,seed=31,t=12000,x=1,Vw0=-.3):
    wi={0:.003,1:.03,2:.4}[d]/x
    return f"{name} d={d} R={R} S={(R+L)/R} N=300 dr=.05 dt=.05 J=1 Tem=.2 TiT=.01 mi=1836 cx=1 cxp=2 lamD=1 nui={nui:.6g} emx=6 resv=1 clo=1 nul={nul:.6g} flo=5 t={t} tw=100 tprof=1000 nem={12*x} nho={24*x} wi={wi} ki=20 kh=2 split=1 seed={seed} uni=1 Vw0={Vw0}"
if __name__=='__main__':
    open('race0.txt','w').write('\n'.join(line(f'r/R{d}_0',d,0,Vw0=0) for d in(0,1,2))+'\n')
