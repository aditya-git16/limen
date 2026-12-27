"""branch.py d rn [key=value ...]: follow the dip state downwards in loss until no dip state is found. Start: a generic profile (no run is read).
C = nul nui L^2/(cs^2 V0), V0 = V of the solver's own state without loss. Writes br_<tag>.csv: C, V, D, b. The last row found and the first C without a dip bracket the end of the dip state."""
import sys,time
from gum import *
kw={k:float(v) for k,v in(a.split('=') for a in sys.argv[3:] if '=' in a)};cap=kw.pop('cap',50.);Cs=kw.pop('Cs',0.);rs=kw.pop('resume',0.);kw={k:int(v) if k in('N','nv','nl','npos') else v for k,v in kw.items()}
d=int(sys.argv[1]);rn=float(sys.argv[2]);s=Box(d,rn=rn,**{**dict(nv=12,nl=3,npos=3),**kw});t0=time.time();tag='d%d_K%g'%(d,rn*rn)+''.join('_%s%g'%z for z in sorted(kw.items()))
u=(s.X-s.R)/s.L;z=gummel(s,.2*np.exp(-(s.X-s.R)/.5)*(1-u),0.,tmax=8.,nit=400,tol=2e-4);V0=z['V'];print(tag,'V0 %.4f ok %s | Tem ln g %.4f'%(V0,z['ok'],s.Tem*np.log(s.J/.39894)),flush=True)
nul=lambda C:C*V0*s.cs**2/(s.nui*s.L**2);C=Cs or {0:9.,1:16.,2:40.}[d]
phi=-.62*np.clip(1-u,0,1)**1.5+.35*np.exp(-(s.X-s.R)/.25);phi-=phi[-1]*u     # generic dip start
rows=[]
if rs: q=np.load('br_%s.npz'%tag);phi=q['phi'];C=float(q['C'])
o=gummel(s,phi,nul(C),tmax=12.,nit=500,tol=2e-4);step=.86;lost=None
def say(C,o): print('  C %6.2f V %+.4f D/L %.3f b %.3f ji/loss %.3f %s it %d %.0fs'%(C,o['V'],o['D'],o['b'],o['ji']/max(o['los'],1e-12),'ok' if o['ok'] else 'NC %.0e'%o['err'],o['it'],time.time()-t0),flush=True)
say(C,o)
if o['D']==0: print('no dip at the start');sys.exit()
good=(C,o);rows.append((C,o['V'],o['D'],o['b'],int(o['ok'])))
while time.time()-t0<cap and step<.985:
    C1=good[0]*step;o=gummel(s,good[1]['phi'],nul(C1),tmax=7.,nit=500,tol=2e-4);say(C1,o)
    if not o['ok'] and not(o['D']>0 and o['err']<2e-3): step=step**.5;continue      # a badly converged state counts neither as found nor as lost; one with a dip and a small error may serve as the next first guess
    if o['D']>0: good=(C1,o);rows.append((C1,o['V'],o['D'],o['b'],int(o['ok'])))
    else: lost=C1;step=step**.5
np.savez('br_%s.npz'%tag,phi=good[1]['phi'],X=s.X,C=good[0],V0=V0)
open('br_%s.csv'%tag,'a' if rs else 'w').write(('' if rs else 'C,V,D_over_L,b,converged\n')+'\n'.join('%.4f,%.5f,%.4f,%.4f,%d'%r for r in rows)+'\n')
print('END',tag,'V0 %.4f dip state found down to C %.2f, lost at %s, V there %+.4f'%(V0,good[0],'%.2f'%lost if lost else 'not reached',good[1]['V']))
