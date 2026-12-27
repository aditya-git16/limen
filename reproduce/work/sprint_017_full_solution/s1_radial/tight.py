"""tight.py J|K std|fine: the states of br_*.csv that met only the loose error (1e-3 to 2e-3), solved again with a longer limit. Read after the verdict of FORECAST_WALLS; no mark hangs on it, no forecast is changed."""
import sys,time
from gum import *
w,g=sys.argv[1:3];d,rn,Tem,f=dict(J=(1,3.5,.15,'br_d1_K12.25_R7_Tem0.15.csv'),K=(2,3.5,.25,'br_d2_K12.25_R7_Tem0.25.csv'))[w]
s=Box(d,rn=rn,R=7.,Tem=Tem,**(dict(nv=12,nl=3,npos=3) if g=='std' else dict(nv=16,nl=4,npos=4)));t0=time.time();u=(s.X-s.R)/s.L
b=np.genfromtxt(f,delimiter=',',names=True);V0=gummel(s,.2*np.exp(-(s.X-s.R)/.5)*(1-u),0.,tmax=30.,nit=2000,tol=2e-4)['V'];nul=lambda C:C*V0*s.cs**2/(s.nui*s.L**2)
phi=-.62*np.clip(1-u,0,1)**1.5+.35*np.exp(-(s.X-s.R)/.25);phi-=phi[-1]*u
print(w,g,'V0 %.4f'%V0,flush=True)
for r in b[b['D_over_L']>0]:
    o=gummel(s,phi,nul(r['C']),tmax=60. if r['converged']<1 else 20.,nit=5000,tol=2e-4)
    if o['D']>0: phi=o['phi']
    print('%s %s C %6.2f | file V %+.4f D/L %.3f flag %d | again V %+.4f D/L %.3f err %.1e %s | dV %+.4f dD %+.3f | %.0fs'%(w,g,r['C'],r['V'],r['D_over_L'],r['converged'],o['V'],o['D'],o['err'],'ok' if o['ok'] else 'NC',o['V']-r['V'],o['D']-r['D_over_L'],time.time()-t0),flush=True)
