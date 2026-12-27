"""fcF.py KEY: solver values at the exact points of the fresh test. Start: end state of the generic branch (no run read)."""
import sys
from gum import *
P={'A':(1,3.,dict(R=10.),'d1_K9_R10',.2071,(5.7,8.)),'B':(2,3.,dict(R=10.),'d2_K9_R10',.1926,(8.9,12.)),'C':(1,4.,dict(Tem=.1),'d1_K16_Tem0.1',.1018,(5.6,10.2)),'D':(2,4.,dict(R=3.),'d2_K16_R3',.2063,(13.2,17.8))}
k=sys.argv[1];d,rn,kw,tag,V0,Cs=P[k];s=Box(d,rn=rn,nv=12,nl=3,npos=3,**kw);phi=np.load('br_%s.npz'%tag)['phi']
for C in Cs:
    nul=C*V0*s.cs**2/(s.nui*s.L**2)
    if C==Cs[1]:
        for q in(.35,.7): phi=gummel(s,phi,(Cs[0]+q*(C-Cs[0]))*V0*s.cs**2/(s.nui*s.L**2),tmax=6.,nit=600,tol=2e-4)['phi']
    o=gummel(s,phi,nul,tmax=20.,nit=2000,tol=2e-4);phi=o['phi'];print('%s d%d K %g %s C %.1f nui %.6g nul %.6g | V %+.4f D/L %.3f b %.3f ok %s err %.0e cur %+.4f %.0fs'%(k,d,rn*rn,kw,C,s.nui,nul,o['V'],o['D'],o['b'],o['ok'],o['err'],o['cur'],o['sec']),flush=True)
