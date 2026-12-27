"""fcF2.py KEY: as fcF.py, but coming down from high loss (generic dip start), so that the dip state is followed from its inside"""
import sys
from gum import *
P={'A':(1,3.,dict(R=10.),.2071,(9.,8.,6.7,5.7)),'C':(1,4.,dict(Tem=.1),.1018,(16.,12.5,10.2,7.5,5.6)),'B':(2,3.,dict(R=10.),.1926,(14.,12.,10.3,8.9))}
k=sys.argv[1];d,rn,kw,V0,Cs=P[k];s=Box(d,rn=rn,nv=12,nl=3,npos=3,**kw);u=(s.X-s.R)/s.L;phi=-.62*np.clip(1-u,0,1)**1.5+.35*np.exp(-(s.X-s.R)/.25);phi-=phi[-1]*u
for C in Cs:
    nul=C*V0*s.cs**2/(s.nui*s.L**2);o=gummel(s,phi,nul,tmax=22. if C in(8.,12.) else 11.,nit=3000,tol=2e-4)
    if o['D']: phi=o['phi']
    print('%s d%d K %g %s C %.1f nui %.6g nul %.6g | V %+.4f D/L %.3f b %.3f ok %s err %.0e cur %+.4f %.0fs'%(k,d,rn*rn,kw,C,s.nui,nul,o['V'],o['D'],o['b'],o['ok'],o['err'],o['cur'],o['sec']),flush=True)
